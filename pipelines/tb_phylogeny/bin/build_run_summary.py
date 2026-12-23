#!/usr/bin/env python3
"""Build results/run.json for the tb-phylogeny VCF-to-tree pipeline.

Compatible with Python 3.6+ (runs inside quay.io/biocontainers/matplotlib:3.1.2--2).
"""
import argparse
import base64
import importlib.util
import json
import pathlib
import sys

UTF8 = "utf-8"


def _load_report_parser(helper_path):
    spec = importlib.util.spec_from_file_location("iqtree_summary_helper", str(helper_path))
    if spec is None or spec.loader is None:
        raise ValueError("Unable to load IQ-TREE summary helper from '{}'".format(helper_path))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.parse_iqtree_report


def _read_json(path):
    return json.loads(pathlib.Path(path).read_text(encoding=UTF8))


def build_summary(
    meta,
    ref_stats,
    prep_stats,
    plot_stats,
    report_info,
    itol_files,
    qc_stats=None,
    cluster_stats=None,
):
    analysis_id = str(meta["analysis_id"])
    fast_mode = bool(meta.get("fast_mode", False))
    bootstrap = 0 if fast_mode else int(meta.get("bootstrap_replicates", 0))
    samples = sorted(str(s) for s in meta.get("samples") or [])
    sample_map = dict(sorted((str(k), str(v)) for k, v in (meta.get("sample_map") or {}).items()))

    outputs = {
        "treefile": "results/{}.treefile".format(analysis_id),
        "newick": "results/{}.nwk".format(analysis_id),
        "iqtree_report": "results/{}.iqtree".format(analysis_id),
        "tree_svg": "results/{}.tree.svg".format(analysis_id),
        "tree_pdf": "results/{}.tree.pdf".format(analysis_id),
        "tree_png": "results/{}.tree.png".format(analysis_id),
        "tree_html": "results/{}.tree.html".format(analysis_id),
        "snp_alignment": "results/{}.snps.fasta".format(analysis_id),
        "snp_distances": "results/{}.snp_distances.tsv".format(analysis_id),
        "clusters_per_sample": "results/{}.clusters_per_sample.csv".format(analysis_id),
        "cluster_summary": "results/{}.cluster_summary.csv".format(analysis_id),
        "qc_summary": "results/qc_summary.csv",
        "shared_mask": "results/reference/shared_mask.bed",
        "run": "results/run.json",
    }
    if itol_files:
        outputs["itol_annotations"] = sorted(itol_files)

    summary = {
        "pipeline": "tb-phylogeny",
        "version": str(meta.get("version") or "0.2.1"),
        "analysis_id": analysis_id,
        "analysis_mode": str(meta.get("analysis_mode") or "standard"),
        "input_mode": str(meta.get("input_mode") or "vcf_folder"),
        "mask_dr_loci": bool(meta.get("mask_dr_loci", True)),
        "min_depth": int(meta.get("min_depth", 10)),
        "max_missing_pct": float(meta.get("max_missing_pct", 10.0)),
        "min_qual": float(meta.get("min_qual", 30.0)),
        "requested_model": str(meta.get("model") or "GTR+G"),
        "selected_model": report_info.get("selected_model") or str(meta.get("model") or "GTR+G"),
        "fast_mode": fast_mode,
        "bootstrap_replicates": bootstrap,
        "include_h37rv_outgroup": bool(meta.get("include_h37rv_outgroup", False)),
        "outgroup": meta.get("outgroup") or None,
        "n_samples": len(samples),
        "n_taxa": int(plot_stats.get("n_taxa", len(samples))),
        "samples": samples,
        "sample_map": sample_map,
        "reference": ref_stats,
        "snp_sites": prep_stats.get("snp_sites"),
        "fconst": prep_stats.get("fconst") or None,
        "iqtree_version": report_info.get("iqtree_version"),
        "log_likelihood": report_info.get("log_likelihood"),
        "total_tree_length": report_info.get("total_tree_length"),
        "itol_files": sorted(itol_files),
        "plot": {
            "layout": plot_stats.get("layout"),
            "show_tip_labels": bool(plot_stats.get("show_tip_labels", False)),
            "has_branch_lengths": bool(plot_stats.get("has_branch_lengths", False)),
            "max_depth": plot_stats.get("max_depth"),
            "annotated": bool(plot_stats.get("annotated", False)),
        },
        "outputs": outputs,
    }
    if qc_stats is not None:
        summary["qc_summary"] = {
            "total_samples": qc_stats.get("total_samples", len(samples)),
            "passing_count": qc_stats.get("passing_count", len(samples)),
            "counts": qc_stats.get("counts") or {},
            "depth_mask_unavailable_count": qc_stats.get("depth_mask_unavailable_count", 0),
            "failed_samples": qc_stats.get("failed_samples") or [],
        }
    if cluster_stats is not None:
        summary["cluster_summary"] = cluster_stats
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(description="Build tb-phylogeny run.json summary.")
    parser.add_argument("--meta-b64", required=True)
    parser.add_argument("--reference-stats", required=True)
    parser.add_argument("--prep-stats", required=True)
    parser.add_argument("--plot-stats", required=True)
    parser.add_argument("--iqtree-report", required=True)
    parser.add_argument("--iqtree-summary-helper", required=True)
    parser.add_argument("--qc-stats", default="")
    parser.add_argument("--cluster-stats", default="")
    parser.add_argument("--itol-manifest", default="")
    parser.add_argument("--output", required=True)
    args = parser.parse_args(argv)

    meta = json.loads(base64.b64decode(args.meta_b64.encode("ascii")).decode(UTF8))
    ref_stats = _read_json(args.reference_stats)
    prep_stats = _read_json(args.prep_stats)
    plot_stats = _read_json(args.plot_stats)
    qc_stats = _read_json(args.qc_stats) if args.qc_stats else None
    cluster_stats = _read_json(args.cluster_stats) if args.cluster_stats else None
    parse_report = _load_report_parser(args.iqtree_summary_helper)
    report_info = parse_report(args.iqtree_report)

    itol_files = []
    if args.itol_manifest:
        manifest_path = pathlib.Path(args.itol_manifest)
        if manifest_path.is_file():
            for line in manifest_path.read_text(encoding=UTF8).splitlines():
                cleaned = line.strip()
                if cleaned:
                    itol_files.append(cleaned)

    summary = build_summary(
        meta,
        ref_stats,
        prep_stats,
        plot_stats,
        report_info,
        itol_files,
        qc_stats=qc_stats,
        cluster_stats=cluster_stats,
    )
    out_path = pathlib.Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding=UTF8)
    return 0


if __name__ == "__main__":
    sys.exit(main())
