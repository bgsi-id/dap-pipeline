#!/usr/bin/env python3
"""Prepare H37Rv reference FASTA and single shared BED mask from TB-Profiler DB.

Extracts the bundled H37Rv genome (who_v3, falling back to tbdb) inside the
pinned TB-Profiler v7.0.1 container and builds one sorted, merged, non-overlapping
3-column BED mask combining:
  1. TB-Profiler's official low-mappability / repetitive mask (bedmask).
  2. PE / PPE / PE_PGRS gene intervals from the bundled H37Rv GFF3.
  3. WHO v3 drug-resistance loci (bed), when --mask-dr-loci is enabled.
  4. Optional user-supplied BED intervals (--extra-mask).

The exact same mask is applied identically to Illumina and ONT isolates.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import pathlib
import re
import shutil
import sys

UTF8 = "utf-8"
PE_PPE_RE = re.compile(r"^(?:PE|PPE)(?:[0-9_]|$)")
H37RV_ALIASES = frozenset({"chromosome", "nc_000962.3", "al123456.3", "h37rv", "mt_h37rv", "mtb_anc"})


def read_primary_contig(fasta_path: pathlib.Path) -> tuple[str, list[str]]:
    chrom = ""
    chunks: list[str] = []
    with fasta_path.open("r", encoding=UTF8) as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if chrom:
                    break
                chrom = line[1:].strip().split(None, 1)[0]
                continue
            chunks.append(line.upper())
    if not chrom or not chunks:
        raise ValueError(f"Reference FASTA '{fasta_path}' contains no sequence")
    return chrom, chunks


def _matches_primary_chrom(raw_chrom: str, primary_chrom: str) -> bool:
    if raw_chrom == primary_chrom:
        return True
    return raw_chrom.lower() in H37RV_ALIASES


def _clamp_interval(start: int, end: int, chrom_len: int) -> tuple[int, int] | None:
    lo = max(0, start)
    hi = min(chrom_len, end)
    return (lo, hi) if hi > lo else None


def parse_bed_intervals(bed_path: pathlib.Path, primary_chrom: str, chrom_len: int) -> list[tuple[int, int]]:
    intervals: list[tuple[int, int]] = []
    with bed_path.open("r", encoding=UTF8, errors="replace") as handle:
        for raw in handle:
            line = raw.strip()
            if not line or line.startswith(("#", "track ", "browser ")):
                continue
            fields = line.split("\t")
            if len(fields) < 3:
                fields = line.split()
            if len(fields) < 3:
                continue
            if not _matches_primary_chrom(fields[0], primary_chrom):
                continue
            try:
                start = int(fields[1])
                end = int(fields[2])
            except ValueError:
                continue
            clamped = _clamp_interval(start, end, chrom_len)
            if clamped is not None:
                intervals.append(clamped)
    return intervals


def _gff_gene_names(attr_col: str) -> list[str]:
    names: list[str] = []
    for part in attr_col.split(";"):
        if "=" not in part:
            continue
        key, value = part.split("=", 1)
        if key.strip() in ("Name", "gene"):
            names.append(value.strip())
    return names


def parse_gff_pe_ppe_intervals(gff_path: pathlib.Path, primary_chrom: str, chrom_len: int) -> list[tuple[int, int]]:
    intervals: list[tuple[int, int]] = []
    with gff_path.open("r", encoding=UTF8, errors="replace") as handle:
        for raw in handle:
            if not raw or raw.startswith("#"):
                continue
            fields = raw.rstrip("\r\n").split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            if not _matches_primary_chrom(fields[0], primary_chrom):
                continue
            if not any(PE_PPE_RE.match(name) for name in _gff_gene_names(fields[8])):
                continue
            try:
                start = int(fields[3]) - 1  # GFF is 1-based inclusive -> BED 0-based half-open
                end = int(fields[4])
            except ValueError:
                continue
            clamped = _clamp_interval(start, end, chrom_len)
            if clamped is not None:
                intervals.append(clamped)
    return intervals


def merge_intervals(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    if not intervals:
        return []
    ordered = sorted(intervals)
    merged: list[tuple[int, int]] = [ordered[0]]
    for start, end in ordered[1:]:
        prev_start, prev_end = merged[-1]
        if start <= prev_end:
            merged[-1] = (prev_start, max(prev_end, end))
        else:
            merged.append((start, end))
    return merged


def write_masked_reference(out_path: pathlib.Path, seq_chunks: list[str], merged: list[tuple[int, int]], taxon: str = "H37Rv") -> None:
    buf = bytearray("".join(seq_chunks).encode("ascii"))
    n_byte = ord("N")
    for start, end in merged:
        buf[start:end] = bytes([n_byte]) * (end - start)
    with out_path.open("w", encoding=UTF8) as handle:
        handle.write(f">{taxon}\n")
        text = buf.decode("ascii")
        for idx in range(0, len(text), 80):
            handle.write(text[idx : idx + 80] + "\n")


def load_tbprofiler_db(db_dir: pathlib.Path | None = None, db_name: str = "") -> dict[str, object]:
    import pathogenprofiler as pp

    resolved_dir = str(db_dir) if db_dir else f"{sys.base_prefix}/share/tbprofiler"
    candidates = [db_name] if db_name else ["who_v3", "tbdb"]
    for name in candidates:
        conf = pp.get_db(resolved_dir, name, verbose=False)
        if conf:
            return conf
    raise ValueError(f"Could not locate TB-Profiler database in '{resolved_dir}' (tried {', '.join(candidates)})")


def prepare_reference(
    *,
    ref_fasta: pathlib.Path,
    bedmask: pathlib.Path | None,
    gff: pathlib.Path | None,
    dr_bed: pathlib.Path | None,
    extra_mask: pathlib.Path | None,
    mask_dr_loci: bool,
    out_dir: pathlib.Path,
    db_version: object = None,
) -> dict[str, object]:
    out_dir.mkdir(parents=True, exist_ok=True)
    out_fasta = out_dir / "h37rv.fasta"
    shutil.copyfile(ref_fasta, out_fasta)
    chrom, seq_chunks = read_primary_contig(out_fasta)
    chrom_len = sum(len(chunk) for chunk in seq_chunks)

    raw_intervals: list[tuple[int, int]] = []
    source_counts: dict[str, int] = {}

    if bedmask and bedmask.is_file():
        items = parse_bed_intervals(bedmask, chrom, chrom_len)
        raw_intervals.extend(items)
        source_counts["bedmask_intervals"] = len(items)
    if gff and gff.is_file():
        items = parse_gff_pe_ppe_intervals(gff, chrom, chrom_len)
        raw_intervals.extend(items)
        source_counts["pe_ppe_gene_intervals"] = len(items)
    if mask_dr_loci and dr_bed and dr_bed.is_file():
        items = parse_bed_intervals(dr_bed, chrom, chrom_len)
        raw_intervals.extend(items)
        source_counts["dr_loci_intervals"] = len(items)
    if extra_mask and extra_mask.is_file():
        items = parse_bed_intervals(extra_mask, chrom, chrom_len)
        raw_intervals.extend(items)
        source_counts["extra_mask_intervals"] = len(items)

    merged = merge_intervals(raw_intervals)
    masked_bp = sum(end - start for start, end in merged)

    mask_path = out_dir / "shared_mask.bed"
    mask_lines = [f"{chrom}\t{start}\t{end}\n" for start, end in merged]
    mask_bytes = "".join(mask_lines).encode(UTF8)
    mask_path.write_bytes(mask_bytes)
    mask_sha256 = hashlib.sha256(mask_bytes).hexdigest()

    write_masked_reference(out_dir / "h37rv.masked.fasta", seq_chunks, merged)
    (out_dir / "chrom_name.txt").write_text(f"{chrom}\n", encoding=UTF8)

    stats: dict[str, object] = {
        "chromosome": chrom,
        "chromosome_length": chrom_len,
        "mask_dr_loci": bool(mask_dr_loci),
        "merged_mask_intervals": len(merged),
        "masked_bp": masked_bp,
        "masked_fraction": round(masked_bp / float(chrom_len), 6),
        "shared_mask_sha256": mask_sha256,
        "mask_sources": source_counts,
        "db_version": db_version,
    }
    (out_dir / "reference_stats.json").write_text(
        json.dumps(stats, indent=2, sort_keys=True) + "\n", encoding=UTF8
    )
    return stats


def _optional_path(value: object) -> pathlib.Path | None:
    if isinstance(value, str) and value.strip():
        return pathlib.Path(value.strip())
    return None


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Prepare H37Rv FASTA and shared mask BED.")
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--mask-dr-loci", action="store_true")
    parser.add_argument("--extra-mask", default="")
    parser.add_argument("--db-dir", default="")
    parser.add_argument("--db-name", default="")
    parser.add_argument("--ref-fasta", default="")
    parser.add_argument("--bedmask", default="")
    parser.add_argument("--gff", default="")
    parser.add_argument("--dr-bed", default="")
    args = parser.parse_args(argv)

    try:
        if args.ref_fasta:
            ref_fasta = pathlib.Path(args.ref_fasta)
            bedmask = _optional_path(args.bedmask)
            gff = _optional_path(args.gff)
            dr_bed = _optional_path(args.dr_bed)
            db_version = None
        else:
            conf = load_tbprofiler_db(_optional_path(args.db_dir), args.db_name)
            ref_val = _optional_path(conf.get("ref"))
            if ref_val is None or not ref_val.is_file():
                raise ValueError("TB-Profiler database is missing 'ref' FASTA")
            ref_fasta = ref_val
            bedmask = _optional_path(conf.get("bedmask"))
            gff = _optional_path(conf.get("gff"))
            dr_bed = _optional_path(conf.get("bed"))
            db_version = conf.get("version")

        prepare_reference(
            ref_fasta=ref_fasta,
            bedmask=bedmask,
            gff=gff,
            dr_bed=dr_bed,
            extra_mask=_optional_path(args.extra_mask),
            mask_dr_loci=bool(args.mask_dr_loci),
            out_dir=pathlib.Path(args.out_dir),
            db_version=db_version,
        )
    except (OSError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
