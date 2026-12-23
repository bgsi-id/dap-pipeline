"""Contract, masking/QC, clustering, annotated plots, HTML viewer, and summary tests for pipelines/tb_phylogeny."""

from __future__ import annotations

import ast
import base64
import csv
import importlib.util
import json
import re
import sys
from pathlib import Path
from types import ModuleType

import pytest
import yaml

PIPELINE_DIR = Path(__file__).resolve().parent
REPO_ROOT = PIPELINE_DIR.parent.parent
IQTREE_DIR = REPO_ROOT / "pipelines" / "iqtree_phylogeny"
MAIN_NF = PIPELINE_DIR / "main.nf"
NEXTFLOW_CONFIG = PIPELINE_DIR / "nextflow.config"
PIPELINE_YAML = PIPELINE_DIR / "pipeline.yaml"
PARAMS_EXAMPLE = PIPELINE_DIR / "params.example.json"
README_MD = PIPELINE_DIR / "README.md"
PREP_REF_SCRIPT = PIPELINE_DIR / "bin" / "prepare_reference.py"
AGG_QC_SCRIPT = PIPELINE_DIR / "bin" / "aggregate_qc.py"
CLUSTER_SCRIPT = PIPELINE_DIR / "bin" / "cluster_and_annotate.py"
RENDER_HTML_SCRIPT = PIPELINE_DIR / "bin" / "render_tree_html.py"
SUMMARY_SCRIPT = PIPELINE_DIR / "bin" / "build_run_summary.py"
RENDER_SCRIPT = IQTREE_DIR / "bin" / "render_tree.py"


def _load_module(script_path: Path, module_name: str):
    spec = importlib.util.spec_from_file_location(module_name, script_path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _install_stub_matplotlib(monkeypatch, recorded_calls: list[dict]):
    class _StubLineCollection:
        def __init__(self, segments, **kwargs):
            self.segments = segments
            self.kwargs = kwargs

    class _StubAxes:
        def add_collection(self, _coll):
            pass

        def scatter(self, xs, ys, **kwargs):
            recorded_calls.append({"kind": "scatter", "xs": list(xs), "ys": list(ys), "kwargs": kwargs})

        def text(self, *args, **kwargs):
            pass

        def plot(self, *args, **kwargs):
            recorded_calls.append({"kind": "plot", "args": args, "kwargs": kwargs})
            return [object()]

        def legend(self, **kwargs):
            recorded_calls.append({"kind": "legend", "kwargs": kwargs})

        def set_xlim(self, *_args, **_kwargs):
            pass

        def set_ylim(self, *_args, **_kwargs):
            pass

        def set_aspect(self, *_args, **_kwargs):
            pass

        def axis(self, *_args, **_kwargs):
            pass

        def set_title(self, *_args, **_kwargs):
            pass

    class _StubFigure:
        def __init__(self):
            self.axes = _StubAxes()

        def tight_layout(self):
            pass

        def savefig(self, target, format="png", **_kwargs):
            Path(target).write_bytes(f"STUB-{format}".encode("ascii"))

    stub_mpl = ModuleType("matplotlib")
    stub_mpl.use = lambda _backend: None
    stub_plt = ModuleType("matplotlib.pyplot")
    stub_plt.subplots = lambda **_kwargs: (_StubFigure(), _StubAxes())
    stub_plt.close = lambda _fig: None
    stub_coll = ModuleType("matplotlib.collections")
    stub_coll.LineCollection = _StubLineCollection
    stub_mpl.pyplot = stub_plt
    stub_mpl.collections = stub_coll
    monkeypatch.setitem(sys.modules, "matplotlib", stub_mpl)
    monkeypatch.setitem(sys.modules, "matplotlib.pyplot", stub_plt)
    monkeypatch.setitem(sys.modules, "matplotlib.collections", stub_coll)


def test_descriptor_catalog_and_shared_images():
    descriptor = yaml.safe_load(PIPELINE_YAML.read_text(encoding="utf-8"))
    assert descriptor["id"] == "tb-phylogeny"
    assert descriptor["version"] == "0.2.1"
    assert descriptor["engine"] == "nextflow"
    assert descriptor["entrypoint"] == "main.nf"
    assert descriptor["data_input"]["allow_project_files_only"] is True

    file_inputs = {item["id"]: item for item in descriptor["data_input"]["file_inputs"]}
    vcf_slot = file_inputs["vcf_folder"]
    assert vcf_slot["kind"] == "folder"
    assert vcf_slot["parameter"] == "vcf_dir_uri"
    assert vcf_slot["required"] is True
    assert vcf_slot["extensions"] == [".vcf.gz", ".vcf"]

    mask_slot = file_inputs["extra_mask_bed"]
    assert mask_slot["kind"] == "file"
    assert mask_slot["parameter"] == "extra_mask_bed_uri"
    assert mask_slot["required"] is False
    assert mask_slot["extensions"] == [".bed"]

    params = {item["name"]: item for item in descriptor["parameters"]}
    assert params["analysis_id"]["required"] is True
    assert not params["analysis_id"].get("advanced")
    assert params["analysis_mode"]["default"] == "standard"
    assert params["analysis_mode"]["options"] == ["standard", "fast"]
    assert not params["analysis_mode"].get("advanced")

    for adv_name in (
        "mask_dr_loci",
        "min_depth",
        "max_missing_pct",
        "min_qual",
        "model",
        "bootstrap_replicates",
        "fast_mode",
        "include_h37rv_outgroup",
        "outgroup",
    ):
        assert params[adv_name].get("advanced") is True

    assert params["mask_dr_loci"]["default"] is True
    assert params["min_depth"]["default"] == 10
    assert params["max_missing_pct"]["default"] == 10
    assert params["min_qual"]["default"] == 30
    assert params["model"]["default"] == "GTR+G"
    assert params["bootstrap_replicates"]["default"] == 1000
    assert params["fast_mode"]["default"] is False
    assert params["include_h37rv_outgroup"]["default"] is False

    outputs = {item["name"]: item["path"] for item in descriptor["outputs"]}
    assert outputs["qc_summary"] == "results/qc_summary.csv"
    assert outputs["shared_mask"] == "results/reference/shared_mask.bed"
    assert outputs["itol_annotations"] == "results/itol/*.itol.txt"
    assert outputs["treefile"] == "results/*.treefile"
    assert outputs["newick"] == "results/*.nwk"
    assert outputs["tree_html"] == "results/*.tree.html"
    assert outputs["snp_distances"] == "results/*.snp_distances.tsv"
    assert outputs["clusters_per_sample"] == "results/*.clusters_per_sample.csv"
    assert outputs["cluster_summary"] == "results/*.cluster_summary.csv"
    assert outputs["run"] == "results/run.json"

    example = json.loads(PARAMS_EXAMPLE.read_text(encoding="utf-8"))
    assert example["analysis_mode"] == "standard"
    assert example["min_depth"] == 10
    assert example["max_missing_pct"] == 10
    assert example["mask_dr_loci"] is True
    assert example["model"] == "GTR+G"

    assert RENDER_SCRIPT.is_file()
    assert (IQTREE_DIR / "bin" / "build_run_summary.py").is_file()

    validate_mod = _load_module(
        REPO_ROOT / ".github" / "scripts" / "validate_catalog.py",
        "validate_catalog_tbphy_test",
    )
    errors, _infos = validate_mod.validate(REPO_ROOT)
    assert errors == []

    images_mod = _load_module(
        REPO_ROOT / ".github" / "scripts" / "list_images.py",
        "list_images_tbphy_test",
    )
    images, _skipped, img_errors = images_mod.discover(REPO_ROOT)
    assert img_errors == []
    tbphy_refs = sorted(
        item["image_ref"]
        for item in images
        if "pipelines/tb_phylogeny/nextflow.config" in item["sources"]
    )
    assert tbphy_refs == [
        "quay.io/biocontainers/bcftools:1.21--h8b25389_0",
        "quay.io/biocontainers/iqtree:2.4.0--h503566f_0",
        "quay.io/biocontainers/matplotlib:3.1.2--2",
        "quay.io/biocontainers/snp-dists:1.2.0--h577a1d6_0",
        "quay.io/biocontainers/snp-sites:2.5.1--h577a1d6_7",
        "quay.io/biocontainers/tb-profiler:7.0.1--pyhdfd78af_0",
    ]


def test_main_nf_and_config_enforce_parallel_consensus_ondemand_and_cap():
    config_text = NEXTFLOW_CONFIG.read_text(encoding="utf-8")
    assert re.search(r"plugins\s*\{\s*id\s+'nf-amazon@3\.9\.2'\s*\}", config_text)
    assert "version = '0.2.1'" in config_text
    assert "karpenter.sh/capacity-type=on-demand,dap.bgsi.go.id/runtime-pool=cpu-amd64-ondemand" in config_text
    assert "params.iqtree_memory_gb = 32" in config_text
    assert "params.iqtree_max_cpus = 16" in config_text
    assert "params.consensus_max_forks = 16" in config_text
    assert "params.snp_dists_image = 'quay.io/biocontainers/snp-dists:1.2.0--h577a1d6_0'" in config_text

    nf_text = MAIN_NF.read_text(encoding="utf-8")
    assert "maxForks 16" in nf_text
    assert "vcf_ambig_mask.bed" in nf_text
    assert "norm_lowcov.bed" in nf_text
    assert "combined_mask.bed" in nf_text
    assert "HAS_FMT_DP" in nf_text
    assert "bcftools consensus -f '${ref_fasta}' -H A -m combined_mask.bed -M N" in nf_text
    assert "bcftools merge" not in nf_text.replace("no bcftools merge", "")
    assert "def is_wgs_vcf_name(" in nf_text
    assert "def build_companion_index(" in nf_text
    assert "process COMPUTE_BAM_LOWCOV" in nf_text
    assert "process AGGREGATE_QC" in nf_text
    assert "process COMPUTE_SNP_DISTANCES" in nf_text
    assert "snp-dists -b -q" in nf_text
    assert "pod nodeSelector: params.on_demand_node_selector" in nf_text
    assert "bounded_iqtree_memory_gb(params.iqtree_memory_gb, task.attempt, 32)" in nf_text
    assert "bounded_iqtree_cpus(params.iqtree_max_cpus, 16)" in nf_text
    assert "-st DNA" in nf_text
    assert "-fconst" in nf_text
    assert "tb-profiler collate" in nf_text
    assert "../iqtree_phylogeny/bin/render_tree.py" in nf_text
    assert "bin/render_tree_html.py" in nf_text
    assert 'SNP_EXPR=\'(QUAL="."' in nf_text
    assert 'SNP_EXPR="(QUAL=\\".\\"' not in nf_text
    assert "path qc_summary_csv" in nf_text
    assert "qc.qc_summary" in nf_text
    assert "def matched = files(pattern)" in nf_text
    assert nf_text.count("\n    stub:\n") == 9


def test_iqtree_phylogeny_also_passes_explicit_dna_type():
    iqtree_nf = (IQTREE_DIR / "main.nf").read_text(encoding="utf-8")
    assert "-st DNA" in iqtree_nf


def test_prepare_reference_merges_masks_normalizes_aliases_and_masks_fasta(tmp_path):
    mod = _load_module(PREP_REF_SCRIPT, "prepare_reference_test")
    ref = tmp_path / "genome.fasta"
    ref.write_text(">Chromosome Mycobacterium tuberculosis H37Rv\n" + "ACGT" * 25 + "\n", encoding="utf-8")

    bedmask = tmp_path / "mask.bed"
    bedmask.write_text(
        "# comment\n"
        "Chromosome\t0\t5\n"
        "NC_000962.3\t4\t10\n"
        "other_contig\t20\t30\n",
        encoding="utf-8",
    )
    gff = tmp_path / "genome.gff"
    gff.write_text(
        "##gff-version 3\n"
        "Chromosome\tRefSeq\tgene\t15\t20\t.\t+\t.\tID=g1;Name=PE_PGRS1\n"
        "Chromosome\tRefSeq\tgene\t25\t30\t.\t+\t.\tID=g2;Name=PPE4\n"
        "Chromosome\tRefSeq\tgene\t35\t40\t.\t+\t.\tID=g3;Name=pepA\n"
        "Chromosome\tRefSeq\tCDS\t45\t50\t.\t+\t.\tID=c1;Name=PE1\n",
        encoding="utf-8",
    )
    dr_bed = tmp_path / "dr.bed"
    dr_bed.write_text("AL123456.3\t18\t25\trpoB\n", encoding="utf-8")
    extra_bed = tmp_path / "extra.bed"
    extra_bed.write_text("H37Rv\t95\t120\n", encoding="utf-8")

    out_dir = tmp_path / "out"
    rc = mod.main([
        "--out-dir", str(out_dir),
        "--ref-fasta", str(ref),
        "--bedmask", str(bedmask),
        "--gff", str(gff),
        "--dr-bed", str(dr_bed),
        "--extra-mask", str(extra_bed),
        "--mask-dr-loci",
    ])
    assert rc == 0
    assert (out_dir / "chrom_name.txt").read_text(encoding="utf-8").strip() == "Chromosome"
    mask_text = (out_dir / "shared_mask.bed").read_text(encoding="utf-8")
    assert mask_text == "Chromosome\t0\t10\nChromosome\t14\t30\nChromosome\t95\t100\n"

    stats = json.loads((out_dir / "reference_stats.json").read_text(encoding="utf-8"))
    assert stats["chromosome"] == "Chromosome"
    assert stats["chromosome_length"] == 100
    assert stats["merged_mask_intervals"] == 3
    assert stats["masked_bp"] == 31
    assert stats["mask_dr_loci"] is True

    masked_lines = (out_dir / "h37rv.masked.fasta").read_text(encoding="utf-8").splitlines()
    assert masked_lines[0] == ">H37Rv"
    seq = "".join(masked_lines[1:])
    assert len(seq) == 100
    assert seq[0:10] == "N" * 10
    assert seq[10:14] == "GTAC"
    assert seq[14:30] == "N" * 16
    assert seq[95:100] == "N" * 5


def test_aggregate_qc_writes_csv_and_enriches_lineage_dr(tmp_path):
    mod = _load_module(AGG_QC_SCRIPT, "agg_qc_test")
    qc_dir = tmp_path / "qc"
    qc_dir.mkdir()
    res_dir = tmp_path / "res"
    res_dir.mkdir()

    (qc_dir / "RSPI_01.qc.json").write_text(
        json.dumps(
            {
                "sample_label": "RSPI_01",
                "qc_status": "PASS",
                "depth_mask_source": "lowcov_bed",
                "genome_breadth_pct": 98.4,
                "callable_missing_pct": 1.6,
                "lowcov_bp": 70000,
                "vcf_ambig_intervals": 3,
                "pass_snps": 910,
                "qc_note": "Passed 4-layer mask QC",
            }
        ),
        encoding="utf-8",
    )
    (qc_dir / "RSP_02.qc.json").write_text(
        json.dumps(
            {
                "sample_label": "RSP_02",
                "qc_status": "WARN",
                "depth_mask_source": "unavailable",
                "genome_breadth_pct": None,
                "callable_missing_pct": 0.4,
                "lowcov_bp": None,
                "vcf_ambig_intervals": 5,
                "pass_snps": 820,
                "qc_note": "depth_mask unavailable",
            }
        ),
        encoding="utf-8",
    )
    (qc_dir / "BAD_03.qc.json").write_text(
        json.dumps(
            {
                "sample_label": "BAD_03",
                "qc_status": "FAIL",
                "depth_mask_source": "bam",
                "genome_breadth_pct": 72.1,
                "callable_missing_pct": 27.9,
                "lowcov_bp": 1200000,
                "vcf_ambig_intervals": 14,
                "pass_snps": 210,
                "qc_note": "Quarantined",
            }
        ),
        encoding="utf-8",
    )
    (res_dir / "RSPI_01.results.json").write_text(
        json.dumps({"id": "RSPI_01", "main_lineage": "lineage2", "sub_lineage": "lineage2.2.1", "drtype": "MDR-TB"}),
        encoding="utf-8",
    )
    (res_dir / "RSP_02.results.json").write_text(
        json.dumps({"id": "RSP_02", "main_lin": "lineage4", "sublin": "lineage4.3", "drtype": "Susceptible"}),
        encoding="utf-8",
    )

    out_csv = tmp_path / "results" / "qc_summary.csv"
    out_json = tmp_path / "qc_stats.json"
    assert mod.main(["--qc-dir", str(qc_dir), "--results-dir", str(res_dir), "--output-csv", str(out_csv), "--output-json", str(out_json)]) == 0

    stats = json.loads(out_json.read_text(encoding="utf-8"))
    assert stats["total_samples"] == 3
    assert stats["passing_count"] == 2
    assert stats["counts"] == {"pass": 1, "warn": 1, "fail": 1}
    assert stats["depth_mask_unavailable_count"] == 1
    assert stats["passing_samples"] == ["RSPI_01", "RSP_02"]
    assert stats["failed_samples"] == ["BAD_03"]
    assert stats["samples"]["RSP_02"]["main_lineage"] == "lineage4"

    with out_csv.open("r", encoding="utf-8", newline="") as handle:
        rows = {row["sample"]: row for row in csv.DictReader(handle)}
    assert rows["RSPI_01"]["drtype"] == "MDR-TB"
    assert rows["RSP_02"]["depth_mask_source"] == "unavailable"
    assert rows["BAD_03"]["qc_status"] == "FAIL"


def test_cluster_and_annotate_computes_5_12_clusters_and_airlock_safe_summary(tmp_path):
    mod = _load_module(CLUSTER_SCRIPT, "cluster_test")
    dist_tsv = tmp_path / "dists.tsv"
    dist_tsv.write_text(
        "\tH37Rv\tRSPI_01\tRSPI_02\tRSP_03\tRSP_04\n"
        "H37Rv\t0\t50\t51\t52\t90\n"
        "RSPI_01\t50\t0\t3\t10\t45\n"
        "RSPI_02\t51\t3\t0\t11\t46\n"
        "RSP_03\t52\t10\t11\t0\t47\n"
        "RSP_04\t90\t45\t46\t47\t0\n",
        encoding="utf-8",
    )
    qc_stats = tmp_path / "qc_stats.json"
    qc_stats.write_text(
        json.dumps(
            {
                "total_samples": 4,
                "passing_count": 4,
                "counts": {"pass": 3, "warn": 1, "fail": 0},
                "depth_mask_unavailable_count": 1,
                "samples": {
                    "RSPI_01": {"main_lineage": "lineage2", "sub_lineage": "lineage2.2.1", "drtype": "MDR-TB", "qc_status": "PASS", "genome_breadth_pct": 99.0, "callable_missing_pct": 1.0, "depth_mask_source": "lowcov_bed"},
                    "RSPI_02": {"main_lineage": "lineage2", "sub_lineage": "lineage2.2.1", "drtype": "MDR-TB", "qc_status": "PASS", "genome_breadth_pct": 98.5, "callable_missing_pct": 1.5, "depth_mask_source": "lowcov_bed"},
                    "RSP_03": {"main_lineage": "lineage2", "sub_lineage": "lineage2.2.1", "drtype": "Susceptible", "qc_status": "WARN", "genome_breadth_pct": None, "callable_missing_pct": 0.5, "depth_mask_source": "unavailable"},
                    "RSP_04": {"main_lineage": "lineage4", "sub_lineage": "lineage4.1", "drtype": "Susceptible", "qc_status": "PASS", "genome_breadth_pct": 99.2, "callable_missing_pct": 0.8, "depth_mask_source": "lowcov_bed"},
                },
            }
        ),
        encoding="utf-8",
    )
    out_per = tmp_path / "per.csv"
    out_sum = tmp_path / "summary.csv"
    out_ann = tmp_path / "ann.json"
    out_stats = tmp_path / "cstats.json"

    assert mod.main([
        "--distance-tsv", str(dist_tsv),
        "--qc-stats", str(qc_stats),
        "--out-per-sample", str(out_per),
        "--out-summary", str(out_sum),
        "--out-annotations", str(out_ann),
        "--out-stats", str(out_stats),
    ]) == 0

    cstats = json.loads(out_stats.read_text(encoding="utf-8"))
    assert cstats["n_isolates"] == 4
    assert cstats["threshold_5snp"] == {"n_clusters": 1, "clustered_isolates": 2, "singleton_isolates": 2}
    assert cstats["threshold_12snp"] == {"n_clusters": 1, "clustered_isolates": 3, "singleton_isolates": 1}

    with out_per.open("r", encoding="utf-8", newline="") as handle:
        per_rows = {r["sample"]: r for r in csv.DictReader(handle)}
    assert "H37Rv" not in per_rows
    assert per_rows["RSPI_01"]["cluster_5snp"] == "C5_001"
    assert per_rows["RSPI_02"]["cluster_5snp"] == "C5_001"
    assert per_rows["RSP_03"]["cluster_5snp"] == "singleton"
    assert per_rows["RSP_03"]["cluster_12snp"] == "C12_001"
    assert per_rows["RSPI_01"]["nearest_neighbor"] == "RSPI_02"
    assert per_rows["RSPI_01"]["nearest_snp_distance"] == "3"

    # Airlock contract check: summary must contain ZERO individual sample IDs or individual headers
    sum_text = out_sum.read_text(encoding="utf-8")
    for sample_id in ("RSPI_01", "RSPI_02", "RSP_03", "RSP_04"):
        assert sample_id not in sum_text
    with out_sum.open("r", encoding="utf-8", newline="") as handle:
        sum_reader = csv.DictReader(handle)
        assert "sample" not in [h.lower() for h in (sum_reader.fieldnames or [])]
        sum_rows = list(sum_reader)
    assert len(sum_rows) == 2
    assert sum_rows[0]["cluster_id"] == "C5_001"
    assert sum_rows[0]["n_isolates"] == "2"
    assert sum_rows[1]["cluster_id"] == "C12_001"
    assert sum_rows[1]["n_isolates"] == "3"


def test_render_tree_annotated_and_interactive_html_are_safe_and_self_contained(tmp_path, monkeypatch):
    recorded: list[dict] = []
    _install_stub_matplotlib(monkeypatch, recorded)

    treefile = tmp_path / "cohort.treefile"
    treefile.write_text("((RSPI_01:0.01,RSPI_02:0.02)98:0.03,(RSP_03:0.02,RSP_04:0.04)95:0.03);", encoding="utf-8")
    ann_path = tmp_path / "annotations.json"
    ann_path.write_text(
        json.dumps(
            {
                "samples": {
                    "RSPI_01": {"main_lineage": "lineage2", "sub_lineage": "lineage2.2.1", "drtype": "MDR-TB", "qc_status": "PASS", "cluster_5snp": "C5_001", "cluster_12snp": "C12_001", "nearest_neighbor": "RSPI_02", "nearest_snp_distance": 3},
                    "RSPI_02": {"main_lineage": "lineage2", "sub_lineage": "lineage2.2.1", "drtype": "MDR-TB", "qc_status": "PASS", "cluster_5snp": "C5_001", "cluster_12snp": "C12_001", "nearest_neighbor": "RSPI_01", "nearest_snp_distance": 3},
                    "RSP_03": {"main_lineage": "lineage4", "drtype": "Susceptible", "qc_status": "WARN", "cluster_5snp": "singleton", "cluster_12snp": "C12_001"},
                    "RSP_04": {"main_lineage": "lineage1", "drtype": "HR-TB", "qc_status": "PASS", "cluster_5snp": "singleton", "cluster_12snp": "singleton"},
                },
                "qc_summary": {"total_samples": 4, "passing_count": 4, "counts": {"pass": 3, "warn": 1, "fail": 0}, "depth_mask_unavailable_count": 1},
                "cluster_summary": {"threshold_5snp": {"n_clusters": 1}, "threshold_12snp": {"n_clusters": 1}},
            }
        ),
        encoding="utf-8",
    )

    render_mod = _load_module(RENDER_SCRIPT, "render_tree_annotated_test")
    assert render_mod.main([
        "--treefile", str(treefile),
        "--out-prefix", str(tmp_path / "tree"),
        "--annotations", str(ann_path),
        "--out-meta", str(tmp_path / "plot_meta.json"),
    ]) == 0
    assert json.loads((tmp_path / "plot_meta.json").read_text(encoding="utf-8"))["annotated"] is True
    assert any(call["kind"] == "scatter" for call in recorded)
    legend_calls = [call for call in recorded if call["kind"] == "legend"]
    assert legend_calls
    assert legend_calls[0]["kwargs"]["title"] == "Lineage & DR"
    dr_plot_labels = [
        call["kwargs"].get("label", "")
        for call in recorded
        if call["kind"] == "plot" and str(call["kwargs"].get("label", "")).startswith("DR: ")
    ]
    assert "DR: MDR-TB" in dr_plot_labels
    assert "DR: Susceptible" in dr_plot_labels

    html_mod = _load_module(RENDER_HTML_SCRIPT, "render_tree_html_test")
    # Also test escaping of '</script>' inside title & sample notes
    ann_xss = json.loads(ann_path.read_text(encoding="utf-8"))
    ann_xss["samples"]["RSP_04"]["sub_lineage"] = "</script><img src=x onerror=alert(1)>"
    ann_path.write_text(json.dumps(ann_xss), encoding="utf-8")

    out_html = tmp_path / "tree.html"
    assert html_mod.main([
        "--treefile", str(treefile),
        "--annotations", str(ann_path),
        "--output", str(out_html),
        "--title", "tb</script><script>alert(1)</script>",
        "--snp-sites", "432",
        "--render-helper", str(RENDER_SCRIPT),
    ]) == 0
    html_text = out_html.read_text(encoding="utf-8")
    external_urls = re.findall(r"https?://(?!www\.w3\.org/2000/svg)[^\s\"'<>]+", html_text)
    assert external_urls == []
    assert "https://" not in html_text
    assert "</script><script>alert(1)" not in html_text
    assert "&lt;/script&gt;" in html_text
    assert "<\\/script><img" in html_text
    assert "depth_mask_unavailable_count" in html_text


def test_tb_phylogeny_scripts_are_python_36_compatible():
    for path in (AGG_QC_SCRIPT, CLUSTER_SCRIPT, RENDER_HTML_SCRIPT, SUMMARY_SCRIPT, RENDER_SCRIPT):
        source = path.read_text(encoding="utf-8")
        tree = ast.parse(source, filename=str(path), feature_version=(3, 6))
        attrs = {node.attr for node in ast.walk(tree) if isinstance(node, ast.Attribute)}
        assert "removesuffix" not in attrs
        assert "removeprefix" not in attrs
        assert not any(
            isinstance(node, ast.ImportFrom) and node.module == "__future__"
            for node in ast.walk(tree)
        )


def test_build_run_summary_includes_reference_samples_and_itol(tmp_path):
    mod = _load_module(SUMMARY_SCRIPT, "tbphy_summary_test")
    ref_stats = tmp_path / "ref.json"
    ref_stats.write_text(json.dumps({"chromosome": "Chromosome", "masked_bp": 410000}), encoding="utf-8")
    prep_stats = tmp_path / "prep.json"
    prep_stats.write_text(json.dumps({"snp_sites": 5432, "fconst": "700000,1300000,1300000,700000"}), encoding="utf-8")
    plot_stats = tmp_path / "plot.json"
    plot_stats.write_text(json.dumps({"n_taxa": 5, "layout": "rectangular", "show_tip_labels": True, "has_branch_lengths": True, "max_depth": 0.01, "annotated": True}), encoding="utf-8")
    qc_stats = tmp_path / "qc_stats.json"
    qc_stats.write_text(json.dumps({"total_samples": 4, "passing_count": 4, "counts": {"pass": 4, "warn": 0, "fail": 0}, "depth_mask_unavailable_count": 0, "failed_samples": []}), encoding="utf-8")
    cluster_stats = tmp_path / "cluster_stats.json"
    cluster_stats.write_text(json.dumps({"n_isolates": 4, "threshold_5snp": {"n_clusters": 1}, "threshold_12snp": {"n_clusters": 1}}), encoding="utf-8")
    report = tmp_path / "tree.iqtree"
    report.write_text(
        "IQ-TREE multicore version 2.4.0 for Linux\n"
        "Model of substitution: GTR+G\n"
        "Log-likelihood of the tree: -54321.1\n"
        "Total tree length (sum of branch lengths): 0.02\n",
        encoding="utf-8",
    )
    itol_manifest = tmp_path / "itol.txt"
    itol_manifest.write_text("results/itol/tbprofiler.lineage.itol.txt\nresults/itol/tbprofiler.dr.itol.txt\n", encoding="utf-8")
    meta_b64 = base64.b64encode(json.dumps({
        "version": "0.2.1",
        "analysis_id": "tb-rspi-01",
        "analysis_mode": "standard",
        "input_mode": "vcf_folder",
        "mask_dr_loci": True,
        "min_depth": 10,
        "max_missing_pct": 10,
        "min_qual": 30,
        "model": "GTR+G",
        "bootstrap_replicates": 1000,
        "fast_mode": True,
        "include_h37rv_outgroup": True,
        "outgroup": "H37Rv",
        "samples": ["S2", "S1", "S4", "S3"],
        "sample_map": {"S1": "s3://b/S1.vcf.gz"},
    }).encode("utf-8")).decode("ascii")
    out_file = tmp_path / "results" / "run.json"

    assert mod.main([
        "--meta-b64", meta_b64,
        "--reference-stats", str(ref_stats),
        "--prep-stats", str(prep_stats),
        "--plot-stats", str(plot_stats),
        "--iqtree-report", str(report),
        "--iqtree-summary-helper", str(IQTREE_DIR / "bin" / "build_run_summary.py"),
        "--qc-stats", str(qc_stats),
        "--cluster-stats", str(cluster_stats),
        "--itol-manifest", str(itol_manifest),
        "--output", str(out_file),
    ]) == 0
    summary = json.loads(out_file.read_text(encoding="utf-8"))
    assert summary["pipeline"] == "tb-phylogeny"
    assert summary["version"] == "0.2.1"
    assert summary["analysis_mode"] == "standard"
    assert summary["min_depth"] == 10
    assert summary["bootstrap_replicates"] == 0
    assert summary["n_samples"] == 4
    assert summary["n_taxa"] == 5
    assert summary["samples"] == ["S1", "S2", "S3", "S4"]
    assert summary["outgroup"] == "H37Rv"
    assert summary["reference"]["masked_bp"] == 410000
    assert summary["qc_summary"]["passing_count"] == 4
    assert summary["cluster_summary"]["threshold_5snp"]["n_clusters"] == 1
    assert summary["outputs"]["tree_html"] == "results/tb-rspi-01.tree.html"
    assert summary["outputs"]["snp_distances"] == "results/tb-rspi-01.snp_distances.tsv"
    assert summary["outputs"]["cluster_summary"] == "results/tb-rspi-01.cluster_summary.csv"
    assert summary["itol_files"] == [
        "results/itol/tbprofiler.dr.itol.txt",
        "results/itol/tbprofiler.lineage.itol.txt",
    ]
    assert summary["log_likelihood"] == pytest.approx(-54321.1)


def test_readme_documents_shared_mask_and_ondemand():
    readme = README_MD.read_text(encoding="utf-8")
    assert "Illumina and ONT" in readme
    assert "shared_mask.bed" in readme
    assert "cpu-amd64-ondemand" in readme
    assert "32 GB" in readme
    assert "bcftools:1.21" in readme
    assert "snp-dists:1.2.0" in readme
    assert "tree.html" in readme
