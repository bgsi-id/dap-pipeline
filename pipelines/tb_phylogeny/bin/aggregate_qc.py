#!/usr/bin/env python3
"""Aggregate per-sample consensus QC JSON reports into qc_summary.csv and qc_stats.json.

Compatible with Python 3.6+ (runs inside quay.io/biocontainers/matplotlib:3.1.2--2).
"""
import argparse
import csv
import json
import pathlib
import sys
from typing import Any, Dict, List, Optional

UTF8 = "utf-8"
K_SAMPLE = "sample"
K_QC_STATUS = "qc_status"
K_DEPTH_MASK_SOURCE = "depth_mask_source"
K_GENOME_BREADTH = "genome_breadth_pct"
K_CALLABLE_MISSING = "callable_missing_pct"
K_LOWCOV_BP = "lowcov_bp"
K_VCF_AMBIG = "vcf_ambig_intervals"
K_PASS_SNPS = "pass_snps"
K_MAIN_LINEAGE = "main_lineage"
K_SUB_LINEAGE = "sub_lineage"
K_DRTYPE = "drtype"
K_QC_NOTE = "qc_note"

QC_COLUMNS = (
    K_SAMPLE,
    K_QC_STATUS,
    K_DEPTH_MASK_SOURCE,
    K_GENOME_BREADTH,
    K_CALLABLE_MISSING,
    K_LOWCOV_BP,
    K_VCF_AMBIG,
    K_PASS_SNPS,
    K_MAIN_LINEAGE,
    K_SUB_LINEAGE,
    K_DRTYPE,
    K_QC_NOTE,
)


def _strip_suffix(text: str, suffix: str) -> str:
    if suffix and text.endswith(suffix):
        return text[: -len(suffix)]
    return text


def _load_tbprofiler_annotations(results_dir: Optional[pathlib.Path]) -> Dict[str, Dict[str, str]]:
    annotations: Dict[str, Dict[str, str]] = {}
    if results_dir is None or not results_dir.is_dir():
        return annotations
    for path in sorted(results_dir.glob("*.json")):
        try:
            payload = json.loads(path.read_text(encoding=UTF8))
        except (OSError, ValueError):
            continue
        if not isinstance(payload, dict):
            continue
        fallback = _strip_suffix(_strip_suffix(path.name, ".results.json"), ".json")
        label = str(payload.get("id") or fallback).strip()
        if not label:
            continue
        annotations[label] = {
            K_MAIN_LINEAGE: str(payload.get(K_MAIN_LINEAGE) or payload.get("main_lin") or ""),
            K_SUB_LINEAGE: str(payload.get(K_SUB_LINEAGE) or payload.get("sublin") or ""),
            K_DRTYPE: str(payload.get(K_DRTYPE) or ""),
        }
    return annotations


def _format_num(value: Any, decimals: int = 2) -> str:
    if value is None or isinstance(value, bool):
        return ""
    try:
        return ("{:." + str(decimals) + "f}").format(float(value))
    except (TypeError, ValueError):
        return ""


def _load_qc_records(qc_dir: pathlib.Path) -> List[Dict[str, Any]]:
    records: List[Dict[str, Any]] = []
    if not qc_dir.is_dir():
        return records
    for path in sorted(qc_dir.glob("*.qc.json")):
        payload = json.loads(path.read_text(encoding=UTF8))
        if isinstance(payload, dict):
            records.append(payload)
    records.sort(key=lambda item: str(item.get("sample_label") or ""))
    return records


def _csv_cell(entry: Dict[str, Any], sample: str, col: str) -> str:
    if col == K_SAMPLE:
        return sample
    if col in (K_GENOME_BREADTH, K_CALLABLE_MISSING):
        return _format_num(entry.get(col))
    val = entry.get(col)
    return "" if val is None else str(val)


def aggregate_qc(
    qc_dir: pathlib.Path,
    results_dir: Optional[pathlib.Path],
    output_csv: pathlib.Path,
    output_json: pathlib.Path,
) -> Dict[str, Any]:
    records = _load_qc_records(qc_dir)
    tb_meta = _load_tbprofiler_annotations(results_dir)

    counts = {"pass": 0, "warn": 0, "fail": 0}
    depth_unavailable = 0
    passing_samples: List[str] = []
    failed_samples: List[str] = []
    per_sample: Dict[str, Dict[str, Any]] = {}

    output_csv.parent.mkdir(parents=True, exist_ok=True)
    with output_csv.open("w", encoding=UTF8, newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(QC_COLUMNS)
        for rec in records:
            sample = str(rec.get("sample_label") or "").strip()
            if not sample:
                continue
            status = str(rec.get(K_QC_STATUS) or "FAIL").upper()
            depth_src = str(rec.get(K_DEPTH_MASK_SOURCE) or "unavailable")
            meta = tb_meta.get(sample, {})

            if status == "PASS":
                counts["pass"] += 1
                passing_samples.append(sample)
            elif status == "WARN":
                counts["warn"] += 1
                passing_samples.append(sample)
            else:
                status = "FAIL"
                counts["fail"] += 1
                failed_samples.append(sample)

            if depth_src == "unavailable":
                depth_unavailable += 1

            entry = {
                K_QC_STATUS: status,
                K_DEPTH_MASK_SOURCE: depth_src,
                K_GENOME_BREADTH: rec.get(K_GENOME_BREADTH),
                K_CALLABLE_MISSING: rec.get(K_CALLABLE_MISSING),
                K_LOWCOV_BP: rec.get(K_LOWCOV_BP),
                K_VCF_AMBIG: rec.get(K_VCF_AMBIG),
                K_PASS_SNPS: rec.get(K_PASS_SNPS),
                K_MAIN_LINEAGE: meta.get(K_MAIN_LINEAGE) or "",
                K_SUB_LINEAGE: meta.get(K_SUB_LINEAGE) or "",
                K_DRTYPE: meta.get(K_DRTYPE) or "",
                K_QC_NOTE: str(rec.get(K_QC_NOTE) or ""),
            }
            per_sample[sample] = entry
            writer.writerow([_csv_cell(entry, sample, col) for col in QC_COLUMNS])

    summary = {
        "total_samples": len(per_sample),
        "passing_count": len(passing_samples),
        "counts": counts,
        "depth_mask_unavailable_count": depth_unavailable,
        "passing_samples": sorted(passing_samples),
        "failed_samples": sorted(failed_samples),
        "samples": per_sample,
    }
    output_json.parent.mkdir(parents=True, exist_ok=True)
    output_json.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding=UTF8)
    return summary


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Aggregate tb-phylogeny per-sample QC reports.")
    parser.add_argument("--qc-dir", required=True)
    parser.add_argument("--results-dir", default="")
    parser.add_argument("--output-csv", required=True)
    parser.add_argument("--output-json", required=True)
    args = parser.parse_args(argv)

    results_path = pathlib.Path(args.results_dir) if args.results_dir else None
    aggregate_qc(
        pathlib.Path(args.qc_dir),
        results_path,
        pathlib.Path(args.output_csv),
        pathlib.Path(args.output_json),
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
