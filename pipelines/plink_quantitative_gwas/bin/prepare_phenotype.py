#!/usr/bin/env python3
"""Validate a quantitative phenotype table against a DAP v2 cohort manifest.

Handles common hospital exports (space-delimited .phen, tab-delimited .tsv,
comma/semicolon Excel CSV, UTF-8 BOM, CRLF, PLINK2 #IID/#FID headers, trailing
blank lines, and PLINK -9 missing codes) and restricts output to approved cohort
members via keep.txt for PLINK2 --keep.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import statistics
import sys
from dataclasses import dataclass
from pathlib import Path

MANIFEST_SCHEMA_V2 = "urn:bgsi:dap:resolved-inputs:2"
DEFAULT_MISSING_TOKENS = frozenset({"", "na", "nan", "n/a", "null", ".", "-9"})
MIN_SAMPLES = 20
MIN_DISTINCT_VALUES = 3
UTF8 = "utf-8"
_FORMULA_PREFIXES = ("=", "+", "-", "@")


@dataclass(frozen=True)
class CohortBundle:
    manifest_sha256: str | None
    dataset: dict
    cohort_name: str
    pack_id: str | None
    version_id: str | None
    receipt_sha256: str | None
    samples: list[str]


def _safe_cell(value: object) -> object:
    if isinstance(value, str) and value.startswith(_FORMULA_PREFIXES):
        try:
            float(value)
        except ValueError:
            return f"'{value}"
    return value


def _load_single_cohort(manifest_path: Path) -> CohortBundle:
    manifest = json.loads(manifest_path.read_text(encoding=UTF8))
    if manifest.get("schema") != MANIFEST_SCHEMA_V2:
        raise ValueError(f"Resolved manifest must use schema {MANIFEST_SCHEMA_V2!r}")
    cohorts = manifest.get("cohorts")
    if not isinstance(cohorts, dict) or not cohorts:
        raise ValueError("Resolved manifest contains no cohorts")
    if len(cohorts) != 1:
        names = ", ".join(sorted(cohorts))
        raise ValueError(
            f"Quantitative GWAS requires a single cohort pack, got {len(cohorts)} ({names})"
        )
    cohort_name, entry = next(iter(cohorts.items()))
    raw_samples = entry.get("samples") if isinstance(entry, dict) else None
    if not isinstance(raw_samples, list) or not raw_samples:
        raise ValueError(f"Cohort {cohort_name!r} contains no samples")
    samples = [str(item).strip() for item in raw_samples if str(item).strip()]
    if len(samples) != len(raw_samples) or len(set(samples)) != len(samples):
        raise ValueError(f"Cohort {cohort_name!r} contains blank or duplicate sample IDs")
    return CohortBundle(
        manifest_sha256=manifest.get("manifest_sha256"),
        dataset=manifest.get("dataset") or {},
        cohort_name=str(cohort_name),
        pack_id=entry.get("pack_id"),
        version_id=entry.get("version_id"),
        receipt_sha256=entry.get("receipt_sha256"),
        samples=samples,
    )


def _detect_delimiter(header_line: str, sample_data_line: str | None) -> str | None:
    """Return a csv delimiter char, or None for whitespace-delimited .phen tables."""
    if "\t" in header_line:
        if sample_data_line is not None and "\t" not in sample_data_line:
            return None
        return "\t"
    for candidate in (",", ";"):
        if candidate in header_line:
            return candidate
    return None


def _iter_table_rows(source: Path) -> tuple[list[str], list[tuple[int, list[str]]]]:
    raw_lines: list[tuple[int, str]] = []
    with source.open(encoding="utf-8-sig", newline="") as handle:
        for line_no, raw_line in enumerate(handle, start=1):
            stripped = raw_line.strip()
            if not stripped or stripped.startswith("##"):
                continue
            raw_lines.append((line_no, raw_line.rstrip("\r\n")))
    if not raw_lines:
        raise ValueError("Phenotype file is empty")

    header_line = raw_lines[0][1]
    first_data = raw_lines[1][1] if len(raw_lines) > 1 else None
    delimiter = _detect_delimiter(header_line, first_data)

    parsed_rows: list[tuple[int, list[str]]] = []
    if delimiter is None:
        header = header_line.split()
        for line_no, text in raw_lines[1:]:
            parsed_rows.append((line_no, text.split()))
    else:
        header = next(csv.reader([header_line], delimiter=delimiter))
        for line_no, text in raw_lines[1:]:
            cells = next(csv.reader([text], delimiter=delimiter))
            if any(cell.strip() for cell in cells):
                parsed_rows.append((line_no, cells))
    return _normalize_header(header), parsed_rows


def _normalize_header(raw_header: list[str]) -> list[str]:
    cleaned = [cell.strip() for cell in raw_header]
    if cleaned and cleaned[0].startswith("#"):
        cleaned[0] = cleaned[0].lstrip("#").strip()
    return cleaned


def _resolve_column_index(header: list[str], requested: str, *, allow_hash: bool = False) -> int:
    target = requested.strip()
    candidates = [target]
    if allow_hash and target.startswith("#"):
        candidates.append(target.lstrip("#").strip())
    for name in candidates:
        matches = [idx for idx, col in enumerate(header) if col == name]
        if len(matches) == 1:
            return matches[0]
        if len(matches) > 1:
            raise ValueError(f"Phenotype file contains duplicate column {name!r}")
    available = ", ".join(repr(col) for col in header if col) or "(none)"
    raise ValueError(
        f"Column {requested!r} not found in phenotype file; available columns: {available}"
    )


def _parse_phenotype_rows(
    rows: list[tuple[int, list[str]]],
    sid_idx: int,
    trait_idx: int,
    missing_tokens: frozenset[str],
) -> tuple[dict[str, float], int]:
    seen: set[str] = set()
    valid: dict[str, float] = {}
    missing_count = 0
    needed = max(sid_idx, trait_idx) + 1

    for line_no, cells in rows:
        if len(cells) < needed:
            raise ValueError(
                f"Line {line_no} has {len(cells)} column(s), expected at least {needed}"
            )
        sample_id = cells[sid_idx].strip()
        if not sample_id:
            raise ValueError(f"Line {line_no} has an empty sample ID")
        if sample_id in seen:
            raise ValueError(f"Duplicate sample ID {sample_id!r} at line {line_no}")
        seen.add(sample_id)

        raw_val = cells[trait_idx].strip()
        if raw_val.lower() in missing_tokens:
            missing_count += 1
            continue
        try:
            numeric = float(raw_val)
        except ValueError as exc:
            raise ValueError(
                f"Quantitative phenotype is not numeric for sample {sample_id!r} at line {line_no}"
            ) from exc
        if not math.isfinite(numeric):
            missing_count += 1
            continue
        valid[sample_id] = numeric
    return valid, missing_count


def _format_mismatch_error(
    bundle: CohortBundle,
    valid_phenotypes: dict[str, float],
    matched_count: int,
    min_samples: int,
) -> str:
    cohort_set = set(bundle.samples)
    unmatched = [sid for sid in valid_phenotypes if sid not in cohort_set][:5]
    expected = bundle.samples[:5]
    details = [
        f"Quantitative GWAS requires at least {min_samples} matched cohort samples with valid numeric phenotypes;",
        f"matched {matched_count} of {len(bundle.samples)} cohort samples",
        f"({len(valid_phenotypes)} valid phenotype rows).",
    ]
    if unmatched:
        details.append(f"Example unmatched phenotype IDs: {', '.join(unmatched)}.")
    if expected:
        details.append(f"Example cohort sample IDs: {', '.join(expected)}.")
    return " ".join(details)


def _write_outputs(
    out_dir: Path,
    bundle: CohortBundle,
    matched: list[tuple[str, float]],
    metrics_rows: list[tuple[str, object]],
    provenance: dict,
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    with (out_dir / "phenotype.tsv").open("w", encoding=UTF8, newline="") as handle:
        handle.write("#FID\tIID\tPHENO1\n")
        for sample_id, value in matched:
            handle.write(f"{sample_id}\t{sample_id}\t{value:.12g}\n")

    with (out_dir / "keep.txt").open("w", encoding=UTF8, newline="") as handle:
        handle.write("#FID\tIID\n")
        for sample_id, _ in matched:
            handle.write(f"{sample_id}\t{sample_id}\n")

    with (out_dir / "phenotype-metrics.tsv").open("w", encoding=UTF8, newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        for key, value in metrics_rows:
            writer.writerow([_safe_cell(key), _safe_cell(value)])

    (out_dir / "provenance.json").write_text(
        json.dumps(provenance, indent=2, sort_keys=True) + "\n",
        encoding=UTF8,
    )


def prepare_phenotype(args: argparse.Namespace) -> None:
    bundle = _load_single_cohort(Path(args.manifest))
    header, rows = _iter_table_rows(Path(args.phenotypes))
    sid_idx = _resolve_column_index(header, args.sample_id_column, allow_hash=True)
    trait_idx = _resolve_column_index(header, args.phenotype_column)

    missing_tokens = set(DEFAULT_MISSING_TOKENS)
    if args.missing_code.lower() == "none":
        missing_tokens.discard("-9")
    elif args.missing_code:
        missing_tokens.add(args.missing_code.strip().lower())

    valid_phenotypes, missing_count = _parse_phenotype_rows(
        rows, sid_idx, trait_idx, frozenset(missing_tokens)
    )
    matched = [
        (sid, valid_phenotypes[sid]) for sid in bundle.samples if sid in valid_phenotypes
    ]
    unmatched_count = len(valid_phenotypes) - len(matched)
    if len(matched) < args.min_samples:
        raise ValueError(
            _format_mismatch_error(bundle, valid_phenotypes, len(matched), args.min_samples)
        )

    values = [value for _, value in matched]
    if len(set(values)) < MIN_DISTINCT_VALUES:
        raise ValueError(
            f"Quantitative GWAS requires at least {MIN_DISTINCT_VALUES} distinct phenotype values"
        )

    metrics_rows: list[tuple[str, object]] = [
        ("cohort_samples", len(bundle.samples)),
        ("phenotype_rows_in", len(rows)),
        ("phenotype_missing_rows", missing_count),
        ("phenotype_unmatched_to_cohort", unmatched_count),
        ("samples_with_phenotype", len(matched)),
        ("phenotype_mean", f"{statistics.fmean(values):.8g}"),
        ("phenotype_sd", f"{statistics.stdev(values):.8g}"),
        ("phenotype_min", f"{min(values):.8g}"),
        ("phenotype_median", f"{statistics.median(values):.8g}"),
        ("phenotype_max", f"{max(values):.8g}"),
    ]
    provenance = {
        "analysis_id": args.cohort_id,
        "pipeline": "GWAS (PLINK2) - quantitative traits",
        "model": "linear --glm hide-covar with standardized PCA covariates",
        "manifest_sha256": bundle.manifest_sha256,
        "dataset": bundle.dataset,
        "cohort": {
            "name": bundle.cohort_name,
            "pack_id": bundle.pack_id,
            "version_id": bundle.version_id,
            "receipt_sha256": bundle.receipt_sha256,
            "cohort_sample_count": len(bundle.samples),
            "phenotyped_sample_count": len(matched),
        },
        "phenotype_column": args.phenotype_column,
        "sample_id_column": args.sample_id_column,
    }
    _write_outputs(Path(args.out_dir), bundle, matched, metrics_rows, provenance)


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--phenotypes", required=True, help="Path to phenotype table (.phen/.tsv/.csv)")
    parser.add_argument("--manifest", required=True, help="Path to DAP resolved-inputs v2 manifest JSON")
    parser.add_argument("--sample-id-column", default="IID", help="Sample ID column name")
    parser.add_argument("--phenotype-column", required=True, help="Quantitative phenotype column name")
    parser.add_argument("--cohort-id", required=True, help="Analysis identifier")
    parser.add_argument("--out-dir", required=True, help="Output directory for prepared PLINK2 inputs")
    parser.add_argument("--missing-code", default="-9", help="Additional PLINK missing value token (or 'none')")
    parser.add_argument("--min-samples", type=int, default=MIN_SAMPLES, help="Minimum matched samples required")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = _build_parser().parse_args(argv)
    try:
        prepare_phenotype(args)
    except (OSError, ValueError, json.JSONDecodeError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
