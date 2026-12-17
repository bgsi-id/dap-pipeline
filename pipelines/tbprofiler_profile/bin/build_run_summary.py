#!/usr/bin/env python3
"""Build a deterministic batch-level results/run.json from TB-Profiler JSON outputs.

Compatible with both TB-Profiler latest (v7.x, metadata nested under ``pipeline``)
and legacy (v3.x, top-level ``tbprofiler_version`` and ``db_version``).
"""

from __future__ import annotations

import argparse
import base64
import json
from pathlib import Path
from typing import Any


def _extract_version_info(doc: dict[str, Any]) -> tuple[str | None, Any]:
    pipeline = doc.get("pipeline")
    if isinstance(pipeline, dict):
        sw_version = pipeline.get("software_version") or doc.get("tbprofiler_version")
        db_version = pipeline.get("db_version") or doc.get("db_version")
        return (str(sw_version) if sw_version else None), db_version
    sw_version = doc.get("tbprofiler_version")
    return (str(sw_version) if sw_version else None), doc.get("db_version")


def _extract_sample_summary(doc: dict[str, Any], sample_id: str) -> dict[str, Any]:
    return {
        "sample_id": sample_id,
        "drtype": doc.get("drtype"),
        "main_lineage": doc.get("main_lineage") or doc.get("main_lin"),
        "sub_lineage": doc.get("sub_lineage") or doc.get("sublin"),
    }


def _load_sample_docs(results_dir: Path) -> dict[str, dict[str, Any]]:
    docs: dict[str, dict[str, Any]] = {}
    if not results_dir.is_dir():
        return docs
    for path in sorted(results_dir.glob("*.json")):
        payload = json.loads(path.read_text(encoding="utf-8"))
        if not isinstance(payload, dict):
            continue
        label = str(payload.get("id") or path.name.removesuffix(".results.json").removesuffix(".json"))
        docs[label] = payload
    return docs


def build_summary(meta: dict[str, Any], results_dir: Path) -> dict[str, Any]:
    records = sorted(
        meta.get("sample_records") or [],
        key=lambda rec: str(rec.get("sample_label") or ""),
    )
    docs = _load_sample_docs(results_dir)

    tbprofiler_version: str | None = None
    db_version: Any = None
    sample_summaries: dict[str, dict[str, Any]] = {}

    for rec in records:
        label = str(rec["sample_label"])
        sample_id = str(rec["sample_id"])
        doc = docs.get(label)
        if doc is None:
            continue
        if tbprofiler_version is None and db_version is None:
            tbprofiler_version, db_version = _extract_version_info(doc)
        sample_summaries[label] = _extract_sample_summary(doc, sample_id)

    return {
        "pipeline": "tbprofiler-profile",
        "batch_id": meta["batch_id"],
        "input_mode": str(meta.get("input_mode") or "pack_manifest"),
        "tbprofiler_version_profile": meta["version_profile"],
        "platform": meta["platform"],
        "call_whole_genome": bool(meta.get("call_whole_genome", False)),
        "generate_itol": bool(meta.get("generate_itol", False)),
        "tbprofiler_version": tbprofiler_version,
        "db_version": db_version,
        "collated": bool(meta.get("collated", False)),
        "collated_files": sorted(meta.get("collated_files") or []),
        "samples": [str(rec["sample_label"]) for rec in records],
        "sample_map": {str(rec["sample_label"]): str(rec["sample_id"]) for rec in records},
        "sample_summaries": sample_summaries,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--meta-b64", required=True, help="Base64-encoded JSON run metadata")
    parser.add_argument("--results-dir", required=True, help="Directory with per-sample *.results.json files")
    parser.add_argument("--output", required=True, help="Destination path for run.json")
    args = parser.parse_args(argv)

    meta = json.loads(base64.b64decode(args.meta_b64).decode("utf-8"))
    summary = build_summary(meta, Path(args.results_dir))

    output_path = Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
