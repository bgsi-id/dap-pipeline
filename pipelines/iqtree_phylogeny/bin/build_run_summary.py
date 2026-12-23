#!/usr/bin/env python3
"""Build results/run.json for the iqtree-phylogeny pipeline.

Compatible with Python 3.6+ (runs inside quay.io/biocontainers/matplotlib:3.1.2--2
alongside render_tree.py).
"""
import argparse
import base64
import json
import pathlib
import re
import sys

UTF8 = "utf-8"
VERSION_RE = re.compile(r"^IQ-TREE\s+(?:(?:multicore\s+)?version\s+)?([0-9][^\s]*)", re.IGNORECASE)
BEST_MODEL_RE = re.compile(r"^Model of substitution:\s*(.+)$", re.IGNORECASE)
LOGL_RE = re.compile(r"^Log-likelihood of the tree:\s*([-+0-9.eE]+)")
TREE_LEN_RE = re.compile(r"^Total tree length \(sum of branch lengths\):\s*([-+0-9.eE]+)")


def parse_iqtree_report(report_path):
    """Extract key summary metrics from an IQ-TREE .iqtree report file."""
    info = {
        "iqtree_version": None,
        "selected_model": None,
        "log_likelihood": None,
        "total_tree_length": None,
    }
    path = pathlib.Path(report_path)
    if not path.is_file():
        return info
    with path.open("r", encoding=UTF8, errors="replace") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if info["iqtree_version"] is None:
                m = VERSION_RE.match(line)
                if m:
                    info["iqtree_version"] = m.group(1)
                    continue
            if info["selected_model"] is None:
                m = BEST_MODEL_RE.match(line)
                if m:
                    info["selected_model"] = m.group(1).strip()
                    continue
            if info["log_likelihood"] is None:
                m = LOGL_RE.match(line)
                if m:
                    info["log_likelihood"] = float(m.group(1))
                    continue
            if info["total_tree_length"] is None:
                m = TREE_LEN_RE.match(line)
                if m:
                    info["total_tree_length"] = float(m.group(1))
                    continue
    return info


def build_summary(meta, aln_stats, prep_stats, plot_stats, report_info):
    analysis_id = str(meta["analysis_id"])
    fast_mode = bool(meta.get("fast_mode", False))
    bootstrap = 0 if fast_mode else int(meta.get("bootstrap_replicates", 0))
    snps_extracted = bool(prep_stats.get("snps_extracted", False))
    outputs = {
        "treefile": "results/{}.treefile".format(analysis_id),
        "newick": "results/{}.nwk".format(analysis_id),
        "iqtree_report": "results/{}.iqtree".format(analysis_id),
        "tree_svg": "results/{}.tree.svg".format(analysis_id),
        "tree_pdf": "results/{}.tree.pdf".format(analysis_id),
        "tree_png": "results/{}.tree.png".format(analysis_id),
        "run": "results/run.json",
    }
    if snps_extracted:
        outputs["snp_alignment"] = "results/{}.snps.fasta".format(analysis_id)

    return {
        "pipeline": "iqtree-phylogeny",
        "version": str(meta.get("version") or "0.1.0"),
        "analysis_id": analysis_id,
        "requested_model": str(meta.get("model") or "GTR+G"),
        "selected_model": report_info.get("selected_model") or str(meta.get("model") or "GTR+G"),
        "fast_mode": fast_mode,
        "bootstrap_replicates": bootstrap,
        "extract_snps": bool(meta.get("extract_snps", True)),
        "snps_extracted": snps_extracted,
        "fconst": prep_stats.get("fconst") or None,
        "outgroup": aln_stats.get("outgroup"),
        "input_format": aln_stats.get("format"),
        "source_name": aln_stats.get("source_name"),
        "n_taxa": int(aln_stats.get("n_taxa", 0)),
        "alignment_length": int(aln_stats.get("alignment_length", 0)),
        "snp_sites": prep_stats.get("snp_sites"),
        "taxa_sha256": aln_stats.get("taxa_sha256"),
        "iqtree_version": report_info.get("iqtree_version"),
        "log_likelihood": report_info.get("log_likelihood"),
        "total_tree_length": report_info.get("total_tree_length"),
        "plot": {
            "layout": plot_stats.get("layout"),
            "show_tip_labels": bool(plot_stats.get("show_tip_labels", False)),
            "has_branch_lengths": bool(plot_stats.get("has_branch_lengths", False)),
            "max_depth": plot_stats.get("max_depth"),
        },
        "outputs": outputs,
    }


def _read_json(path):
    return json.loads(pathlib.Path(path).read_text(encoding=UTF8))


def main(argv=None):
    parser = argparse.ArgumentParser(description="Build iqtree-phylogeny run.json summary.")
    parser.add_argument("--meta-b64", required=True)
    parser.add_argument("--alignment-stats", required=True)
    parser.add_argument("--prep-stats", required=True)
    parser.add_argument("--plot-stats", required=True)
    parser.add_argument("--iqtree-report", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args(argv)

    meta = json.loads(base64.b64decode(args.meta_b64.encode("ascii")).decode(UTF8))
    aln_stats = _read_json(args.alignment_stats)
    prep_stats = _read_json(args.prep_stats)
    plot_stats = _read_json(args.plot_stats)
    report_info = parse_iqtree_report(args.iqtree_report)

    summary = build_summary(meta, aln_stats, prep_stats, plot_stats, report_info)
    out_path = pathlib.Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding=UTF8)
    return 0


if __name__ == "__main__":
    sys.exit(main())
