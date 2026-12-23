#!/usr/bin/env python3
"""Compute single-linkage SNP transmission clusters and merge tree annotations.

Compatible with Python 3.6+ (runs inside quay.io/biocontainers/matplotlib:3.1.2--2).
Writes both:
  1. <analysis_id>.clusters_per_sample.csv (My Data preview-only per-isolate detail)
  2. <analysis_id>.cluster_summary.csv (Airlock-safe aggregate cluster summary:
     zero individual sample identifiers or individual-level header columns)
  3. annotations.json & cluster_stats.json for plotting, interactive HTML viewer, and run.json
"""
import argparse
import csv
import json
import pathlib
import sys
from typing import Any, Dict, List, Optional, Tuple

UTF8 = "utf-8"
REFERENCE_TAXON = "H37Rv"
REFERENCE_LABEL = "Reference"
REF_CLUSTER_TAG = "reference"
UNKNOWN_LABEL = "Unknown"
THRESHOLDS = (5, 12)

K_SAMPLE = "sample"
K_MAIN_LINEAGE = "main_lineage"
K_SUB_LINEAGE = "sub_lineage"
K_DRTYPE = "drtype"
K_QC_STATUS = "qc_status"
K_DEPTH_MASK_SOURCE = "depth_mask_source"
K_CLUSTER_5 = "cluster_5snp"
K_CLUSTER_5_SIZE = "cluster_5snp_size"
K_CLUSTER_12 = "cluster_12snp"
K_CLUSTER_12_SIZE = "cluster_12snp_size"
K_NEAREST_NEIGHBOR = "nearest_neighbor"
K_NEAREST_DIST = "nearest_snp_distance"

K_THRESHOLD_SNP = "threshold_snp"
K_CLUSTER_ID = "cluster_id"
K_N_ISOLATES = "n_isolates"
K_DOM_LINEAGE = "dominant_lineage"
K_LIN_BREAKDOWN = "lineage_breakdown"
K_DR_BREAKDOWN = "dr_breakdown"
K_MIN_INTERNAL = "min_internal_snp"
K_MAX_INTERNAL = "max_internal_snp"
K_MEMBERS = "members"

PER_SAMPLE_COLUMNS = (
    K_SAMPLE,
    K_MAIN_LINEAGE,
    K_SUB_LINEAGE,
    K_DRTYPE,
    K_QC_STATUS,
    K_CLUSTER_5,
    K_CLUSTER_5_SIZE,
    K_CLUSTER_12,
    K_CLUSTER_12_SIZE,
    K_NEAREST_NEIGHBOR,
    K_NEAREST_DIST,
)
SUMMARY_COLUMNS = (
    K_THRESHOLD_SNP,
    K_CLUSTER_ID,
    K_N_ISOLATES,
    K_DOM_LINEAGE,
    K_LIN_BREAKDOWN,
    K_DR_BREAKDOWN,
    K_MIN_INTERNAL,
    K_MAX_INTERNAL,
)


def parse_distance_matrix(tsv_path: pathlib.Path) -> Tuple[List[str], Dict[Tuple[str, str], int]]:
    lines = [
        line
        for line in tsv_path.read_text(encoding=UTF8).splitlines()
        if line.strip()
    ]
    if len(lines) < 2:
        raise ValueError("SNP distance matrix must include a header and at least one isolate row")
    header = lines[0].split("\t")
    col_taxa = [tok.strip() for tok in header[1:]]
    if not col_taxa:
        raise ValueError("SNP distance matrix header is missing taxon columns")

    distances: Dict[Tuple[str, str], int] = {}
    row_taxa: List[str] = []
    for line in lines[1:]:
        parts = line.split("\t")
        taxon = parts[0].strip()
        if not taxon:
            continue
        row_taxa.append(taxon)
        for col_idx, raw_val in enumerate(parts[1 : len(col_taxa) + 1]):
            other = col_taxa[col_idx]
            val = int(float(raw_val.strip()))
            distances[(taxon, other)] = val
    return row_taxa, distances


def _cluster_single_linkage(
    taxa: List[str],
    distances: Dict[Tuple[str, str], int],
    threshold: int,
) -> Tuple[Dict[str, Tuple[str, int]], List[Dict[str, Any]]]:
    ordered = sorted(taxa)
    parent = {item: item for item in ordered}

    def find(node: str) -> str:
        while parent[node] != node:
            parent[node] = parent[parent[node]]
            node = parent[node]
        return node

    def union(a: str, b: str) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            if ra < rb:
                parent[rb] = ra
            else:
                parent[ra] = rb

    for idx, left in enumerate(ordered):
        for right in ordered[idx + 1 :]:
            dist = distances.get((left, right), distances.get((right, left)))
            if dist is not None and dist <= threshold:
                union(left, right)

    groups: Dict[str, List[str]] = {}
    for taxon in ordered:
        groups.setdefault(find(taxon), []).append(taxon)

    multi_groups = sorted(
        (sorted(members) for members in groups.values() if len(members) >= 2),
        key=lambda members: (-len(members), members[0]),
    )

    assignments: Dict[str, Tuple[str, int]] = {}
    clusters: List[Dict[str, Any]] = []
    prefix = "C{}_".format(threshold)
    for idx, members in enumerate(multi_groups, 1):
        cluster_id = "{}{:03d}".format(prefix, idx)
        size = len(members)
        for member in members:
            assignments[member] = (cluster_id, size)
        pair_dists = []
        for i, m1 in enumerate(members):
            for m2 in members[i + 1 :]:
                val = distances.get((m1, m2), distances.get((m2, m1)))
                if val is not None:
                    pair_dists.append(val)
        clusters.append(
            {
                K_THRESHOLD_SNP: threshold,
                K_CLUSTER_ID: cluster_id,
                K_MEMBERS: members,
                K_N_ISOLATES: size,
                K_MIN_INTERNAL: min(pair_dists) if pair_dists else 0,
                K_MAX_INTERNAL: max(pair_dists) if pair_dists else 0,
            }
        )

    for taxon in ordered:
        if taxon not in assignments:
            assignments[taxon] = ("singleton", 1)

    return assignments, clusters


def _tally_breakdown(values: List[str]) -> Tuple[str, str]:
    counts: Dict[str, int] = {}
    for raw in values:
        label = raw.strip() if raw and raw.strip() else UNKNOWN_LABEL
        counts[label] = counts.get(label, 0) + 1
    ranked = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))
    dominant = ranked[0][0] if ranked else UNKNOWN_LABEL
    formatted = "; ".join("{}: {}".format(k, v) for k, v in ranked)
    return dominant, formatted


def _nearest_neighbor(
    taxon: str,
    isolates: List[str],
    distances: Dict[Tuple[str, str], int],
) -> Tuple[str, Optional[int]]:
    best_other = ""
    best_dist: Optional[int] = None
    for other in sorted(isolates):
        if other == taxon:
            continue
        val = distances.get((taxon, other), distances.get((other, taxon)))
        if val is None:
            continue
        if best_dist is None or val < best_dist:
            best_dist = val
            best_other = other
    return best_other, best_dist


def _fmt_cell(row: Dict[str, Any], col: str, sample: str = "") -> str:
    if col == K_SAMPLE:
        return sample
    val = row.get(col)
    return "" if val is None else str(val)


def cluster_and_annotate(
    *,
    distance_tsv: pathlib.Path,
    qc_stats_path: pathlib.Path,
    out_per_sample: pathlib.Path,
    out_summary: pathlib.Path,
    out_annotations: pathlib.Path,
    out_stats: pathlib.Path,
) -> Dict[str, Any]:
    row_taxa, distances = parse_distance_matrix(distance_tsv)
    qc_stats = json.loads(qc_stats_path.read_text(encoding=UTF8))
    qc_samples = qc_stats.get("samples") or {}

    isolates = sorted(taxon for taxon in row_taxa if taxon != REFERENCE_TAXON)
    assign_5, clusters_5 = _cluster_single_linkage(isolates, distances, 5)
    assign_12, clusters_12 = _cluster_single_linkage(isolates, distances, 12)

    out_per_sample.parent.mkdir(parents=True, exist_ok=True)
    sample_annotations: Dict[str, Dict[str, Any]] = {}
    with out_per_sample.open("w", encoding=UTF8, newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(PER_SAMPLE_COLUMNS)
        for sample in isolates:
            meta = qc_samples.get(sample, {})
            c5_id, c5_size = assign_5[sample]
            c12_id, c12_size = assign_12[sample]
            nn_id, nn_dist = _nearest_neighbor(sample, isolates, distances)

            entry = {
                "is_reference": False,
                K_MAIN_LINEAGE: str(meta.get(K_MAIN_LINEAGE) or UNKNOWN_LABEL),
                K_SUB_LINEAGE: str(meta.get(K_SUB_LINEAGE) or ""),
                K_DRTYPE: str(meta.get(K_DRTYPE) or UNKNOWN_LABEL),
                K_QC_STATUS: str(meta.get(K_QC_STATUS) or ""),
                "breadth_pct": meta.get("genome_breadth_pct"),
                "missing_pct": meta.get("callable_missing_pct"),
                K_DEPTH_MASK_SOURCE: meta.get(K_DEPTH_MASK_SOURCE) or "unavailable",
                K_CLUSTER_5: c5_id,
                K_CLUSTER_5_SIZE: c5_size,
                K_CLUSTER_12: c12_id,
                K_CLUSTER_12_SIZE: c12_size,
                K_NEAREST_NEIGHBOR: nn_id,
                K_NEAREST_DIST: nn_dist,
            }
            sample_annotations[sample] = entry
            writer.writerow([_fmt_cell(entry, col, sample) for col in PER_SAMPLE_COLUMNS])

    if REFERENCE_TAXON in row_taxa:
        sample_annotations[REFERENCE_TAXON] = {
            "is_reference": True,
            K_MAIN_LINEAGE: REFERENCE_LABEL,
            K_SUB_LINEAGE: REFERENCE_TAXON,
            K_DRTYPE: REFERENCE_LABEL,
            K_QC_STATUS: "PASS",
            "breadth_pct": 100.0,
            "missing_pct": 0.0,
            K_DEPTH_MASK_SOURCE: REF_CLUSTER_TAG,
            K_CLUSTER_5: REF_CLUSTER_TAG,
            K_CLUSTER_5_SIZE: 1,
            K_CLUSTER_12: REF_CLUSTER_TAG,
            K_CLUSTER_12_SIZE: 1,
            K_NEAREST_NEIGHBOR: "",
            K_NEAREST_DIST: None,
        }

    out_summary.parent.mkdir(parents=True, exist_ok=True)
    summary_rows: List[Dict[str, Any]] = []
    with out_summary.open("w", encoding=UTF8, newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(SUMMARY_COLUMNS)
        for cluster in clusters_5 + clusters_12:
            lineages = [str((qc_samples.get(m) or {}).get(K_MAIN_LINEAGE) or UNKNOWN_LABEL) for m in cluster[K_MEMBERS]]
            drs = [str((qc_samples.get(m) or {}).get(K_DRTYPE) or UNKNOWN_LABEL) for m in cluster[K_MEMBERS]]
            dom_lin, lin_break = _tally_breakdown(lineages)
            _, dr_break = _tally_breakdown(drs)
            summary_row = {
                K_THRESHOLD_SNP: cluster[K_THRESHOLD_SNP],
                K_CLUSTER_ID: cluster[K_CLUSTER_ID],
                K_N_ISOLATES: cluster[K_N_ISOLATES],
                K_DOM_LINEAGE: dom_lin,
                K_LIN_BREAKDOWN: lin_break,
                K_DR_BREAKDOWN: dr_break,
                K_MIN_INTERNAL: cluster[K_MIN_INTERNAL],
                K_MAX_INTERNAL: cluster[K_MAX_INTERNAL],
            }
            summary_rows.append(summary_row)
            writer.writerow([_fmt_cell(summary_row, col) for col in SUMMARY_COLUMNS])

    clustered_5 = sum(c[K_N_ISOLATES] for c in clusters_5)
    clustered_12 = sum(c[K_N_ISOLATES] for c in clusters_12)
    cluster_stats = {
        K_N_ISOLATES: len(isolates),
        "threshold_5snp": {
            "n_clusters": len(clusters_5),
            "clustered_isolates": clustered_5,
            "singleton_isolates": len(isolates) - clustered_5,
        },
        "threshold_12snp": {
            "n_clusters": len(clusters_12),
            "clustered_isolates": clustered_12,
            "singleton_isolates": len(isolates) - clustered_12,
        },
        "clusters": summary_rows,
    }
    annotations_payload = {
        "samples": sample_annotations,
        "qc_summary": {
            "total_samples": qc_stats.get("total_samples", 0),
            "passing_count": qc_stats.get("passing_count", 0),
            "counts": qc_stats.get("counts") or {},
            "depth_mask_unavailable_count": qc_stats.get("depth_mask_unavailable_count", 0),
        },
        "cluster_summary": cluster_stats,
    }

    out_annotations.parent.mkdir(parents=True, exist_ok=True)
    out_annotations.write_text(json.dumps(annotations_payload, indent=2, sort_keys=True) + "\n", encoding=UTF8)
    out_stats.parent.mkdir(parents=True, exist_ok=True)
    out_stats.write_text(json.dumps(cluster_stats, indent=2, sort_keys=True) + "\n", encoding=UTF8)
    return cluster_stats


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Compute SNP transmission clusters and merge annotations.")
    parser.add_argument("--distance-tsv", required=True)
    parser.add_argument("--qc-stats", required=True)
    parser.add_argument("--out-per-sample", required=True)
    parser.add_argument("--out-summary", required=True)
    parser.add_argument("--out-annotations", required=True)
    parser.add_argument("--out-stats", required=True)
    args = parser.parse_args(argv)

    cluster_and_annotate(
        distance_tsv=pathlib.Path(args.distance_tsv),
        qc_stats_path=pathlib.Path(args.qc_stats),
        out_per_sample=pathlib.Path(args.out_per_sample),
        out_summary=pathlib.Path(args.out_summary),
        out_annotations=pathlib.Path(args.out_annotations),
        out_stats=pathlib.Path(args.out_stats),
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
