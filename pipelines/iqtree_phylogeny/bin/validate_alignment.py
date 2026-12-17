#!/usr/bin/env python3
"""Stream-validate a FASTA or PHYLIP alignment for IQ-TREE phylogeny.

Reads plain or gzip-compressed inputs in bounded memory (safe for 1,000+
whole-genome bacterial alignments), enforces at least 4 unique taxon IDs,
rejects blank/duplicate IDs and ragged FASTA sequence lengths, verifies an
optional outgroup ID, and writes an uncompressed normalized alignment copy
plus JSON metadata and a one-word format marker ('fasta' or 'phy').
"""
import argparse
import gzip
import hashlib
import json
import pathlib
import re
import sys

MIN_TAXA = 4
GZIP_MAGIC = b"\x1f\x8b"
PHYLIP_HEADER_RE = re.compile(r"^\s*(\d+)\s+(\d+)\s*$")
UNSAFE_TAXON_CHARS = set("():;,[]'\" \t\r\n")
UTF8 = "utf-8"


def is_gzip_file(path):
    with path.open("rb") as handle:
        return handle.read(2) == GZIP_MAGIC


def open_text_stream(path):
    if is_gzip_file(path):
        return gzip.open(path, "rt", encoding=UTF8)
    return path.open("r", encoding=UTF8)


def _validate_taxon_id(taxon_id, seen):
    if not taxon_id:
        raise ValueError("Alignment contains a sequence with an empty taxon ID")
    if any(ch in UNSAFE_TAXON_CHARS for ch in taxon_id):
        raise ValueError(
            "Taxon ID '{}' contains unsupported Newick or whitespace characters".format(taxon_id)
        )
    if taxon_id in seen:
        raise ValueError("Alignment contains duplicate taxon ID '{}'".format(taxon_id))
    seen.add(taxon_id)


def _finalize_fasta_record(current_id, current_len, expected_len):
    if current_id is None:
        return expected_len
    if current_len <= 0:
        raise ValueError("Sequence '{}' is empty".format(current_id))
    if expected_len is None:
        return current_len
    if current_len != expected_len:
        raise ValueError(
            "Sequence '{}' length {} does not match expected alignment length {}".format(
                current_id, current_len, expected_len
            )
        )
    return expected_len


def _stream_fasta(first_line, stream, out_handle):
    seen = set()
    current_id = None
    current_len = 0
    expected_len = None

    def handle_line(raw_line):
        nonlocal current_id, current_len, expected_len
        stripped = raw_line.strip()
        if not stripped:
            return
        if stripped.startswith(">"):
            expected_len = _finalize_fasta_record(current_id, current_len, expected_len)
            header = stripped[1:].strip()
            taxon_id = header.split(None, 1)[0] if header else ""
            _validate_taxon_id(taxon_id, seen)
            current_id = taxon_id
            current_len = 0
            out_handle.write(">{}\n".format(taxon_id))
            return
        if current_id is None:
            raise ValueError("FASTA alignment must start with a '>' header line")
        seq_chunk = "".join(stripped.split())
        if seq_chunk:
            current_len += len(seq_chunk)
            out_handle.write(seq_chunk + "\n")

    handle_line(first_line)
    for line in stream:
        handle_line(line)
    expected_len = _finalize_fasta_record(current_id, current_len, expected_len)
    return seen, expected_len or 0


def _stream_phylip(first_line, stream, out_handle):
    match = PHYLIP_HEADER_RE.match(first_line)
    if not match:
        raise ValueError("Invalid PHYLIP header line")
    n_taxa = int(match.group(1))
    aln_len = int(match.group(2))
    if n_taxa < MIN_TAXA:
        raise ValueError("PHYLIP alignment must contain at least {} taxa (got {})".format(MIN_TAXA, n_taxa))
    if aln_len <= 0:
        raise ValueError("PHYLIP alignment length must be positive")
    out_handle.write("{} {}\n".format(n_taxa, aln_len))

    seen = set()
    for line in stream:
        stripped = line.strip()
        if not stripped:
            continue
        if len(seen) < n_taxa:
            taxon_id = stripped.split(None, 1)[0]
            _validate_taxon_id(taxon_id, seen)
        out_handle.write(line.rstrip("\r\n") + "\n")

    if len(seen) != n_taxa:
        raise ValueError(
            "PHYLIP header declared {} taxa, found {}".format(n_taxa, len(seen))
        )
    return seen, aln_len


def validate_alignment(input_path, out_alignment, out_stats, out_format, outgroup=None):
    src = pathlib.Path(input_path)
    gzipped = is_gzip_file(src)
    out_aln_path = pathlib.Path(out_alignment)
    out_aln_path.parent.mkdir(parents=True, exist_ok=True)

    with open_text_stream(src) as stream:
        first_line = ""
        for raw_line in stream:
            if raw_line.strip():
                first_line = raw_line
                break
        if not first_line:
            raise ValueError("Alignment file is empty")

        stripped_first = first_line.strip()
        if stripped_first.startswith(">"):
            aln_format = "fasta"
            with out_aln_path.open("w", encoding=UTF8) as out_handle:
                seen, aln_len = _stream_fasta(first_line, stream, out_handle)
        elif PHYLIP_HEADER_RE.match(stripped_first):
            aln_format = "phy"
            with out_aln_path.open("w", encoding=UTF8) as out_handle:
                seen, aln_len = _stream_phylip(first_line, stream, out_handle)
        else:
            raise ValueError(
                "Unrecognized alignment format; expected multi-FASTA (starting with '>') or PHYLIP"
            )

    if len(seen) < MIN_TAXA:
        raise ValueError(
            "Alignment must contain at least {} unique taxa (found {})".format(MIN_TAXA, len(seen))
        )
    if aln_len <= 0:
        raise ValueError("Alignment length must be greater than zero")

    cleaned_outgroup = outgroup.strip() if isinstance(outgroup, str) and outgroup.strip() else None
    if cleaned_outgroup and cleaned_outgroup not in seen:
        raise ValueError("Outgroup taxon '{}' was not found in the alignment".format(cleaned_outgroup))

    digest = hashlib.sha256("\n".join(sorted(seen)).encode(UTF8)).hexdigest()
    stats = {
        "source_name": src.name,
        "format": aln_format,
        "is_gzipped": gzipped,
        "n_taxa": len(seen),
        "alignment_length": aln_len,
        "outgroup": cleaned_outgroup,
        "taxa_sha256": digest,
    }

    stats_path = pathlib.Path(out_stats)
    stats_path.parent.mkdir(parents=True, exist_ok=True)
    stats_path.write_text(json.dumps(stats, indent=2, sort_keys=True) + "\n", encoding=UTF8)

    fmt_path = pathlib.Path(out_format)
    fmt_path.parent.mkdir(parents=True, exist_ok=True)
    fmt_path.write_text(aln_format + "\n", encoding=UTF8)
    return stats


def main(argv=None):
    parser = argparse.ArgumentParser(description="Validate a FASTA or PHYLIP alignment for IQ-TREE.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--out-alignment", required=True)
    parser.add_argument("--out-stats", required=True)
    parser.add_argument("--out-format", required=True)
    parser.add_argument("--outgroup", default="")
    args = parser.parse_args(argv)
    try:
        validate_alignment(
            args.input,
            args.out_alignment,
            args.out_stats,
            args.out_format,
            outgroup=args.outgroup or None,
        )
    except (OSError, UnicodeDecodeError, ValueError, EOFError) as exc:
        print("ERROR: {}".format(exc), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
