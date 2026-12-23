#!/usr/bin/env python3
"""Build results/run.json and results/qc_summary.csv from TB-Profiler outputs.

Compatible with both TB-Profiler latest (v7.x, metadata nested under ``pipeline``)
and legacy (v3.x PyPy, top-level ``tbprofiler_version`` and ``db_version``), and
kept compatible with Python 3.6+ syntax (no ``str.removesuffix`` or PEP 604).
"""

import argparse
import base64
import csv
import json
import math
import statistics
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

MIN_VALID_DEPTH = 10.0
MIN_PASS_DEPTH = 30.0
K_BREADTH = "genome_breadth_10x_pct"
K_MEAN_DEPTH = "genome_mean_depth"
K_LOWCOV_BP = "lowcov_bp"
K_SAMPLE_LABEL = "sample_label"
QC_CSV_COLUMNS = (
    "sample",
    "qc_status",
    "reported_drtype",
    "raw_tbprofiler_drtype",
    "main_lineage",
    "sub_lineage",
    "target_median_depth",
    "pct_reads_mapped",
    "num_reads_mapped",
    K_BREADTH,
    K_MEAN_DEPTH,
    "qc_note",
)


def _strip_suffix(text: str, suffix: str) -> str:
    if suffix and text.endswith(suffix):
        return text[: -len(suffix)]
    return text


def _parse_float(value: Any) -> Optional[float]:
    if value is None or isinstance(value, bool):
        return None
    text = str(value).strip()
    if not text or text in ("-", "NA", "N/A", "null", "None"):
        return None
    try:
        parsed = float(text)
    except ValueError:
        return None
    if math.isnan(parsed) or math.isinf(parsed):
        return None
    return parsed


def _parse_int(value: Any) -> Optional[int]:
    parsed = _parse_float(value)
    if parsed is None:
        return None
    return int(round(parsed))


def _extract_version_info(doc: Dict[str, Any]) -> Tuple[Optional[str], Any]:
    pipeline = doc.get("pipeline")
    if isinstance(pipeline, dict):
        sw_version = pipeline.get("software_version") or doc.get("tbprofiler_version")
        db_version = pipeline.get("db_version") or doc.get("db_version")
        return (str(sw_version) if sw_version else None), db_version
    sw_version = doc.get("tbprofiler_version")
    return (str(sw_version) if sw_version else None), doc.get("db_version")


def _extract_target_median_depth(qc: Dict[str, Any]) -> Optional[float]:
    for key in ("target_median_depth", "median_depth"):
        direct = _parse_float(qc.get(key))
        if direct is not None:
            return direct
    target_qc = qc.get("target_qc")
    if isinstance(target_qc, list):
        depths = []
        for entry in target_qc:
            if isinstance(entry, dict):
                val = _parse_float(entry.get("median_depth"))
                if val is not None:
                    depths.append(val)
        if depths:
            return float(statistics.median(depths))
    return None


def _extract_doc_qc(doc: Dict[str, Any]) -> Dict[str, Any]:
    qc = doc.get("qc")
    if not isinstance(qc, dict):
        return {
            "target_median_depth": None,
            "pct_reads_mapped": None,
            "num_reads_mapped": None,
        }
    pct = _parse_float(qc.get("percent_reads_mapped"))
    if pct is None:
        pct = _parse_float(qc.get("pct_reads_mapped"))
    return {
        "target_median_depth": _extract_target_median_depth(qc),
        "pct_reads_mapped": pct,
        "num_reads_mapped": _parse_int(qc.get("num_reads_mapped")),
    }


def _load_collated_qc(collated_csv: Optional[Path]) -> Dict[str, Dict[str, Any]]:
    metrics: Dict[str, Dict[str, Any]] = {}
    if collated_csv is None or not collated_csv.is_file():
        return metrics
    with collated_csv.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames or "sample" not in reader.fieldnames:
            return metrics
        for row in reader:
            sample = str(row.get("sample") or "").strip()
            if not sample:
                continue
            metrics[sample] = {
                "target_median_depth": _parse_float(row.get("target_median_depth")),
                "pct_reads_mapped": _parse_float(row.get("pct_reads_mapped")),
                "num_reads_mapped": _parse_int(row.get("num_reads_mapped")),
            }
    return metrics


def _merge_qc(doc_qc: Dict[str, Any], collated_qc: Optional[Dict[str, Any]]) -> Dict[str, Any]:
    if not collated_qc:
        return doc_qc
    merged = {}
    for key in ("target_median_depth", "pct_reads_mapped", "num_reads_mapped"):
        val = collated_qc.get(key)
        merged[key] = doc_qc.get(key) if val is None else val
    return merged


def _evaluate_qc(
    depth: Optional[float],
    reads_mapped: Optional[int],
    raw_drtype: Optional[str],
) -> Tuple[str, Optional[str], str]:
    if reads_mapped is not None and reads_mapped <= 0:
        status = "FAIL"
        note = (
            "No reads mapped to M. tuberculosis (0 reads). "
            "Do not interpret as Susceptible; check FASTQ quality or species."
        )
    elif depth is not None and depth < MIN_VALID_DEPTH:
        status = "FAIL"
        note = (
            "Target median depth is {:.1f}x (minimum {:.0f}x). "
            "Do not interpret resistance call; check coverage or FASTQ input."
        ).format(depth, MIN_VALID_DEPTH)
    elif depth is not None and depth < MIN_PASS_DEPTH:
        status = "WARN"
        note = (
            "Borderline target median depth ({:.1f}x; >={:.0f}x recommended). "
            "Review low-coverage loci before interpreting."
        ).format(depth, MIN_PASS_DEPTH)
    elif depth is not None:
        status = "PASS"
        note = "Coverage OK ({:.1f}x target median depth).".format(depth)
    else:
        status = "UNKNOWN"
        note = (
            "Coverage metrics were not reported by TB-Profiler (e.g., legacy v3 output). "
            "Review the raw report before interpreting."
        )

    if status == "FAIL":
        reported = (
            "QC_FAIL (unreliable - raw: {})".format(raw_drtype)
            if raw_drtype
            else "QC_FAIL (unreliable)"
        )
    else:
        reported = raw_drtype
    return status, reported, note


def _load_coverage_stats(coverage_dir: Optional[Path]) -> Dict[str, Dict[str, Any]]:
    stats: Dict[str, Dict[str, Any]] = {}
    if coverage_dir is None or not coverage_dir.is_dir():
        return stats
    for path in sorted(coverage_dir.glob("*.coverage_stats.json")):
        payload = json.loads(path.read_text(encoding="utf-8"))
        if not isinstance(payload, dict):
            continue
        fallback = _strip_suffix(path.name, ".coverage_stats.json")
        label = str(payload.get(K_SAMPLE_LABEL) or fallback)
        stats[label] = {
            K_BREADTH: _parse_float(payload.get("breadth_ge_min_depth_pct")),
            K_MEAN_DEPTH: _parse_float(payload.get("mean_depth")),
            K_LOWCOV_BP: _parse_int(payload.get(K_LOWCOV_BP)),
            "genome_length": _parse_int(payload.get("genome_length")),
        }
    return stats


def _extract_sample_summary(
    doc: Dict[str, Any],
    sample_id: str,
    collated_qc: Optional[Dict[str, Any]] = None,
    coverage_qc: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    raw_drtype = doc.get("drtype")
    qc = _merge_qc(_extract_doc_qc(doc), collated_qc)
    cov = coverage_qc or {}
    qc_status, reported_drtype, qc_note = _evaluate_qc(
        qc["target_median_depth"], qc["num_reads_mapped"], raw_drtype
    )
    return {
        "sample_id": sample_id,
        "drtype": raw_drtype,
        "reported_drtype": reported_drtype,
        "main_lineage": doc.get("main_lineage") or doc.get("main_lin"),
        "sub_lineage": doc.get("sub_lineage") or doc.get("sublin"),
        "target_median_depth": qc["target_median_depth"],
        "pct_reads_mapped": qc["pct_reads_mapped"],
        "num_reads_mapped": qc["num_reads_mapped"],
        K_BREADTH: cov.get(K_BREADTH),
        K_MEAN_DEPTH: cov.get(K_MEAN_DEPTH),
        K_LOWCOV_BP: cov.get(K_LOWCOV_BP),
        "qc_status": qc_status,
        "qc_note": qc_note,
    }


def _load_sample_docs(results_dir: Path) -> Dict[str, Dict[str, Any]]:
    docs: Dict[str, Dict[str, Any]] = {}
    if not results_dir.is_dir():
        return docs
    for path in sorted(results_dir.glob("*.json")):
        payload = json.loads(path.read_text(encoding="utf-8"))
        if not isinstance(payload, dict):
            continue
        fallback = _strip_suffix(_strip_suffix(path.name, ".results.json"), ".json")
        label = str(payload.get("id") or fallback)
        docs[label] = payload
    return docs


def _fmt_metric(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, float):
        return "{:.2f}".format(value)
    return str(value)


def write_qc_csv(report: Dict[str, Any], qc_csv_path: Path) -> None:
    qc_csv_path.parent.mkdir(parents=True, exist_ok=True)
    summaries = report.get("sample_summaries") or {}
    with qc_csv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(QC_CSV_COLUMNS)
        for label in sorted(summaries.keys()):
            item = summaries[label]
            writer.writerow(
                [
                    label,
                    item.get("qc_status") or "",
                    item.get("reported_drtype") or "",
                    item.get("drtype") or "",
                    item.get("main_lineage") or "",
                    item.get("sub_lineage") or "",
                    _fmt_metric(item.get("target_median_depth")),
                    _fmt_metric(item.get("pct_reads_mapped")),
                    _fmt_metric(item.get("num_reads_mapped")),
                    _fmt_metric(item.get(K_BREADTH)),
                    _fmt_metric(item.get(K_MEAN_DEPTH)),
                    item.get("qc_note") or "",
                ]
            )


def build_summary(
    meta: Dict[str, Any],
    results_dir: Path,
    collated_csv: Optional[Path] = None,
    coverage_dir: Optional[Path] = None,
) -> Dict[str, Any]:
    records = sorted(
        meta.get("sample_records") or [],
        key=lambda rec: str(rec.get(K_SAMPLE_LABEL) or ""),
    )
    docs = _load_sample_docs(results_dir)
    collated_qc_map = _load_collated_qc(collated_csv)
    coverage_map = _load_coverage_stats(coverage_dir)

    tbprofiler_version: Optional[str] = None
    db_version: Any = None
    sample_summaries: Dict[str, Dict[str, Any]] = {}
    qc_counts = {"pass": 0, "warn": 0, "fail": 0, "unknown": 0}

    for rec in records:
        label = str(rec[K_SAMPLE_LABEL])
        sample_id = str(rec["sample_id"])
        doc = docs.get(label)
        if doc is None:
            continue
        if tbprofiler_version is None and db_version is None:
            tbprofiler_version, db_version = _extract_version_info(doc)
        entry = _extract_sample_summary(
            doc,
            sample_id,
            collated_qc_map.get(label),
            coverage_map.get(label),
        )
        sample_summaries[label] = entry
        bucket = str(entry["qc_status"]).lower()
        if bucket in qc_counts:
            qc_counts[bucket] += 1

    return {
        "pipeline": "tbprofiler-profile",
        "batch_id": meta["batch_id"],
        "input_mode": str(meta.get("input_mode") or "pack_manifest"),
        "tbprofiler_version_profile": meta["version_profile"],
        "platform": meta["platform"],
        "call_whole_genome": bool(meta.get("call_whole_genome", False)),
        "generate_itol": bool(meta.get("generate_itol", False)),
        "min_depth": int(meta.get("min_depth", 10)),
        "tbprofiler_version": tbprofiler_version,
        "db_version": db_version,
        "collated": bool(meta.get("collated", False)),
        "collated_files": sorted(meta.get("collated_files") or []),
        "qc_thresholds": {
            "min_valid_depth": MIN_VALID_DEPTH,
            "min_pass_depth": MIN_PASS_DEPTH,
        },
        "qc_summary": qc_counts,
        "samples": [str(rec[K_SAMPLE_LABEL]) for rec in records],
        "sample_map": {str(rec[K_SAMPLE_LABEL]): str(rec["sample_id"]) for rec in records},
        "sample_summaries": sample_summaries,
    }


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--meta-b64", required=True, help="Base64-encoded JSON run metadata")
    parser.add_argument("--results-dir", required=True, help="Directory with per-sample *.results.json files")
    parser.add_argument("--coverage-dir", default=None, help="Optional directory with per-sample *.coverage_stats.json files")
    parser.add_argument("--collated-csv", default=None, help="Optional collated tbprofiler.csv with QC columns")
    parser.add_argument("--qc-csv", default=None, help="Optional destination path for results/qc_summary.csv")
    parser.add_argument("--output", required=True, help="Destination path for run.json")
    args = parser.parse_args(argv)

    meta = json.loads(base64.b64decode(args.meta_b64).decode("utf-8"))
    collated_path = Path(args.collated_csv) if args.collated_csv else None
    coverage_path = Path(args.coverage_dir) if args.coverage_dir else None
    summary = build_summary(
        meta,
        Path(args.results_dir),
        collated_csv=collated_path,
        coverage_dir=coverage_path,
    )

    output_path = Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    if args.qc_csv:
        write_qc_csv(summary, Path(args.qc_csv))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
