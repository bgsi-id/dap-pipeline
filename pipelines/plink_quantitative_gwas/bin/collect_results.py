#!/usr/bin/env python3
"""Stream PLINK2 quantitative GWAS summary statistics into bounded-memory reports.

Compatible with Python 3.6+ (including quay.io/biocontainers/matplotlib:3.1.2--2)
so WGS-scale summary statistics (10-40M variants) run in constant bounded RAM:
  - Top-100 hits via fixed-size heap (preserves p == 0.0 underflows)
  - Genomic inflation factor (lambda_gc) from exact/histogram p-value distribution
  - Manhattan and QQ PNG plots with background pixel-grid thinning at WGS scale
  - Structured summary.json and provenance.json matching plink_gwas
"""
import argparse
import csv
import heapq
import json
import math
import pathlib
import sys

TOP_K = 100
GW_SIGNIFICANCE = 5e-8
SUGGESTIVE_SIGNIFICANCE = 1e-5
P_PLOT_FLOOR = 1e-300
MEDIAN_CHI2_1DF = 0.454936423119572
HIST_MAX_LOG10P = 5.0
HIST_BIN_WIDTH = 0.005
HIST_BIN_COUNT = int(round(HIST_MAX_LOG10P / HIST_BIN_WIDTH))
MANHATTAN_BIN_BP = 250_000
MANHATTAN_HIGH_LOG10P = 3.0
MAX_TAIL_POINTS = 100_000
MAX_MANHATTAN_HIGH_POINTS = 200_000
UTF8 = "utf-8"
COLOR_EVEN = "#3155b7"
COLOR_ODD = "#b21f35"
CHROM_ALIASES = {"X": 23, "Y": 24, "XY": 25, "M": 26, "MT": 26}


def chromosome_label(value):
    label = str(value).strip()
    if label.lower().startswith("chr"):
        return label[3:]
    return label


def chromosome_key(value):
    label = chromosome_label(value).upper()
    try:
        number = int(label)
        return (number if number > 0 else 10_000, label)
    except ValueError:
        return (CHROM_ALIASES.get(label, 10_000), label)


def safe_neg_log10(p_value):
    clamped = p_value if p_value > P_PLOT_FLOOR else P_PLOT_FLOOR
    return -math.log10(clamped)


def _p_to_chi2_1df(p_value):
    """Exact 1-df chi-square quantile from two-sided p-value using math.erfc."""
    if p_value >= 1.0:
        return 0.0
    target = p_value if p_value > P_PLOT_FLOOR else P_PLOT_FLOOR
    low = 0.0
    high = 40.0
    inv_sqrt2 = 1.0 / math.sqrt(2.0)
    for _ in range(60):
        mid = 0.5 * (low + high)
        if math.erfc(mid * inv_sqrt2) > target:
            low = mid
        else:
            high = mid
    z_score = 0.5 * (low + high)
    return z_score * z_score


class StreamingGwasCollector:
    """Single-pass bounded-memory aggregator for PLINK2 .glm.linear files."""

    def __init__(self, top_k=TOP_K, max_exact_points=50_000):
        self.top_k = top_k
        self.max_exact_points = max_exact_points
        self.fieldnames = []
        self.tested_variants = 0
        self.genome_wide_significant = 0
        self.suggestive_variants = 0
        self._top_heap = []  # max-heap of (-p, -row_index, row_dict)
        self._exact_mode = True
        self._exact_log10p = []
        self._exact_manhattan = []  # (chrom_key, pos, log10p)
        self._hist = [0] * HIST_BIN_COUNT
        self._tail_heap = []  # min-heap of log10p for values >= HIST_MAX_LOG10P
        self._tail_count = 0
        self._bg_grid = set()  # (chrom_key, pos_bin, log10p_centi)
        self._high_manhattan = []  # min-heap of (log10p, chrom_key, pos)
        self._chrom_max = {}
        self._chrom_labels = {}

    def _switch_to_bounded(self):
        self._exact_mode = False
        for log10p in self._exact_log10p:
            self._record_qq_bounded(log10p)
        self._exact_log10p = []
        for ckey, pos, log10p in self._exact_manhattan:
            self._record_manhattan_bounded(ckey, pos, log10p)
        self._exact_manhattan = []

    def _record_qq_bounded(self, log10p):
        if log10p < HIST_MAX_LOG10P:
            idx = int(log10p / HIST_BIN_WIDTH)
            if idx < 0:
                idx = 0
            elif idx >= HIST_BIN_COUNT:
                idx = HIST_BIN_COUNT - 1
            self._hist[idx] += 1
            return
        self._tail_count += 1
        if len(self._tail_heap) < MAX_TAIL_POINTS:
            heapq.heappush(self._tail_heap, log10p)
        elif log10p > self._tail_heap[0]:
            heapq.heapreplace(self._tail_heap, log10p)

    def _record_manhattan_bounded(self, ckey, pos, log10p):
        if log10p >= MANHATTAN_HIGH_LOG10P:
            entry = (log10p, ckey, pos)
            if len(self._high_manhattan) < MAX_MANHATTAN_HIGH_POINTS:
                heapq.heappush(self._high_manhattan, entry)
            elif entry > self._high_manhattan[0]:
                heapq.heapreplace(self._high_manhattan, entry)
            return
        self._bg_grid.add((ckey, pos // MANHATTAN_BIN_BP, int(round(log10p * 100))))

    def _record_top_hit(self, p_value, row_index, row):
        entry = (-p_value, -row_index, row)
        if len(self._top_heap) < self.top_k:
            heapq.heappush(self._top_heap, entry)
        elif entry > self._top_heap[0]:
            heapq.heapreplace(self._top_heap, entry)

    def _record_position(self, row, log10p):
        chrom = str(row.get("#CHROM") or row.get("CHROM") or "").strip()
        try:
            pos = int(row.get("POS", ""))
        except (TypeError, ValueError):
            return
        if not chrom or pos < 0:
            return
        ckey = chromosome_key(chrom)
        prev_max = self._chrom_max.get(ckey, 0)
        if pos > prev_max:
            self._chrom_max[ckey] = pos
        if ckey not in self._chrom_labels:
            self._chrom_labels[ckey] = chromosome_label(chrom)
        if self._exact_mode:
            self._exact_manhattan.append((ckey, pos, log10p))
        else:
            self._record_manhattan_bounded(ckey, pos, log10p)

    @staticmethod
    def _parse_valid_p(row):
        raw_p = row.get("P")
        if raw_p is None:
            return None
        try:
            p_value = float(raw_p)
        except (TypeError, ValueError):
            return None
        if not math.isfinite(p_value) or p_value < 0.0 or p_value > 1.0:
            return None
        return p_value

    def _record_variant(self, p_value, row_index, row):
        self.tested_variants += 1
        if p_value <= GW_SIGNIFICANCE:
            self.genome_wide_significant += 1
        if p_value <= SUGGESTIVE_SIGNIFICANCE:
            self.suggestive_variants += 1
        self._record_top_hit(p_value, row_index, row)
        log10p = safe_neg_log10(p_value)
        if self._exact_mode and self.tested_variants > self.max_exact_points:
            self._switch_to_bounded()
        if self._exact_mode:
            self._exact_log10p.append(log10p)
        else:
            self._record_qq_bounded(log10p)
        self._record_position(row, log10p)

    def consume_file(self, path):
        with path.open(encoding=UTF8, newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            self.fieldnames = list(reader.fieldnames or [])
            for row_index, row in enumerate(reader):
                p_value = self._parse_valid_p(row)
                if p_value is not None:
                    self._record_variant(p_value, row_index, row)

    def top_hits(self):
        ordered = sorted(self._top_heap, key=lambda item: (-item[0], -item[1]))
        return [item[2] for item in ordered]

    def median_p(self):
        if self.tested_variants == 0:
            return None
        if self._exact_mode:
            vals = sorted(self._exact_log10p)
            mid = len(vals) // 2
            med_log10p = vals[mid] if len(vals) % 2 == 1 else 0.5 * (vals[mid - 1] + vals[mid])
            return 10.0 ** (-med_log10p)
        target_rank = self.tested_variants / 2.0
        cumulative = 0
        for idx, count in enumerate(self._hist):
            cumulative += count
            if cumulative >= target_rank:
                med_log10p = (idx + 0.5) * HIST_BIN_WIDTH
                return 10.0 ** (-med_log10p)
        if self._tail_heap:
            return 10.0 ** (-min(self._tail_heap))
        return 10.0 ** (-HIST_MAX_LOG10P)

    def lambda_gc(self):
        med = self.median_p()
        if med is None:
            return None
        return round(_p_to_chi2_1df(med) / MEDIAN_CHI2_1DF, 4)

    def qq_series(self):
        total = self.tested_variants
        if total == 0:
            return [], []
        if self._exact_mode:
            observed = sorted(self._exact_log10p, reverse=True)
            expected = [-math.log10((i + 0.5) / float(total)) for i in range(total)]
            return expected, observed
        expected = []
        observed = []
        # Exact tail points (highest -log10(p), smallest ranks 1..k)
        tail_sorted = sorted(self._tail_heap, reverse=True)
        for rank_idx, obs_val in enumerate(tail_sorted):
            expected.append(-math.log10((rank_idx + 0.5) / float(total)))
            observed.append(obs_val)
        # Histogram bins from highest to lowest
        rank_cursor = self._tail_count
        for idx in range(HIST_BIN_COUNT - 1, -1, -1):
            count = self._hist[idx]
            if count == 0:
                continue
            mid_rank = rank_cursor + 0.5 * count
            expected.append(-math.log10(mid_rank / float(total)))
            observed.append((idx + 0.5) * HIST_BIN_WIDTH)
            rank_cursor += count
        return expected, observed

    def _iter_manhattan_raw(self):
        if self._exact_mode:
            for item in self._exact_manhattan:
                yield item
            return
        for ckey, pos_bin, log10p_centi in self._bg_grid:
            yield (ckey, pos_bin * MANHATTAN_BIN_BP, log10p_centi / 100.0)
        for log10p, ckey, pos in self._high_manhattan:
            yield (ckey, pos, log10p)

    def manhattan_points(self):
        if not self._chrom_max:
            return [], [], [], [], []
        ordered_keys = sorted(self._chrom_max)
        offsets = {}
        cursor = 0
        for ckey in ordered_keys:
            offsets[ckey] = cursor
            cursor += self._chrom_max[ckey] + 1
        chrom_colors = {
            ckey: (COLOR_EVEN if idx % 2 == 0 else COLOR_ODD)
            for idx, ckey in enumerate(ordered_keys)
        }
        ticks = [offsets[ckey] + self._chrom_max[ckey] / 2.0 for ckey in ordered_keys]
        labels = [self._chrom_labels[ckey] for ckey in ordered_keys]

        xs, ys, colors = [], [], []
        for ckey, pos, log10p in self._iter_manhattan_raw():
            xs.append(offsets[ckey] + pos)
            ys.append(log10p)
            colors.append(chrom_colors[ckey])
        return xs, ys, colors, ticks, labels


def _render_plots(collector, out_dir, prefix):
    if collector.tested_variants == 0:
        return
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return

    xs, ys, colors, ticks, labels = collector.manhattan_points()
    if xs:
        plt.figure(figsize=(16, 7))
        plt.scatter(xs, ys, c=colors, s=3, linewidths=0, rasterized=True)
        plt.axhline(-math.log10(GW_SIGNIFICANCE), color=COLOR_ODD, linestyle="--", linewidth=1, label="P = 5e-8")
        plt.axhline(-math.log10(SUGGESTIVE_SIGNIFICANCE), color="#777777", linestyle=":", linewidth=1, label="P = 1e-5")
        plt.xticks(ticks, labels)
        plt.xlabel("Chromosome")
        plt.ylabel("-log10(P)")
        plt.title("Manhattan plot")
        plt.legend(frameon=False, loc="upper right")
        plt.tight_layout()
        plt.savefig(str(out_dir / "{}.manhattan.png".format(prefix)), dpi=180)
        plt.close()

    expected, observed = collector.qq_series()
    if expected:
        limit = max(max(expected), max(observed))
        if limit <= 0.0:
            limit = 1.0
        plt.figure(figsize=(7, 7))
        plt.scatter(expected, observed, s=3, linewidths=0, rasterized=True)
        plt.plot([0, limit], [0, limit], color=COLOR_ODD, linewidth=1)
        plt.xlim(0, limit * 1.02)
        plt.ylim(0, limit * 1.02)
        plt.xlabel("Expected -log10(P)")
        plt.ylabel("Observed -log10(P)")
        title = "QQ plot"
        lam = collector.lambda_gc()
        if lam is not None:
            title = "QQ plot (lambda_GC = {:.3f})".format(lam)
        plt.title(title)
        plt.tight_layout()
        plt.savefig(str(out_dir / "{}.qq.png".format(prefix)), dpi=180)
        plt.close()


def _write_reports(collector, args):
    out_dir = pathlib.Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    prefix = args.prefix
    top_hits = collector.top_hits()

    fields = collector.fieldnames if collector.fieldnames else ["ID", "P"]
    with (out_dir / "{}.top-hits.tsv".format(prefix)).open("w", encoding=UTF8, newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(top_hits)

    summary = {
        "tested_variants": collector.tested_variants,
        "genome_wide_significant": collector.genome_wide_significant,
        "suggestive_variants": collector.suggestive_variants,
        "lambda_gc": collector.lambda_gc(),
        "effective_pcs": args.effective_pcs,
        "top_hit": top_hits[0] if top_hits else None,
    }
    (out_dir / "{}.summary.json".format(prefix)).write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n",
        encoding=UTF8,
    )

    if args.provenance_in:
        prov_path = pathlib.Path(args.provenance_in)
        provenance = json.loads(prov_path.read_text(encoding=UTF8))
        provenance["effective_pcs"] = args.effective_pcs
        provenance["tested_variants"] = collector.tested_variants
        provenance["genome_wide_significant"] = collector.genome_wide_significant
        provenance["lambda_gc"] = summary["lambda_gc"]
        if args.parameters_json:
            provenance["parameters"] = json.loads(args.parameters_json)
        (out_dir / "{}.provenance.json".format(prefix)).write_text(
            json.dumps(provenance, indent=2, sort_keys=True) + "\n",
            encoding=UTF8,
        )


def _build_parser():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sumstats", required=True, help="Path to PLINK2 .glm.linear summary statistics")
    parser.add_argument("--out-dir", required=True, help="Results output directory")
    parser.add_argument("--prefix", required=True, help="Output filename prefix (cohort_id)")
    parser.add_argument("--provenance-in", default=None, help="Optional prepared provenance.json to enrich")
    parser.add_argument("--effective-pcs", type=int, default=None, help="Actual PC count used in regression")
    parser.add_argument("--parameters-json", default=None, help="Optional JSON string of QC/GWAS parameters")
    parser.add_argument("--top-k", type=int, default=TOP_K, help="Number of top hits to export")
    parser.add_argument(
        "--max-exact-points",
        type=int,
        default=50_000,
        help="Switch from exact to bounded-memory plot aggregation above this variant count",
    )
    return parser


def main(argv=None):
    args = _build_parser().parse_args(argv)
    collector = StreamingGwasCollector(top_k=args.top_k, max_exact_points=args.max_exact_points)
    collector.consume_file(pathlib.Path(args.sumstats))
    _write_reports(collector, args)
    _render_plots(collector, pathlib.Path(args.out_dir), args.prefix)
    return 0


if __name__ == "__main__":
    sys.exit(main())
