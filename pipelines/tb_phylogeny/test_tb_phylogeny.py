"""Contract, reference/mask builder, and summary tests for pipelines/tb_phylogeny."""

from __future__ import annotations

import base64
import importlib.util
import json
import re
from pathlib import Path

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
SUMMARY_SCRIPT = PIPELINE_DIR / "bin" / "build_run_summary.py"


def _load_module(script_path: Path, module_name: str):
    spec = importlib.util.spec_from_file_location(module_name, script_path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_descriptor_catalog_and_shared_images():
    descriptor = yaml.safe_load(PIPELINE_YAML.read_text(encoding="utf-8"))
    assert descriptor["id"] == "tb-phylogeny"
    assert descriptor["version"] == "0.1.0"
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
    assert params["mask_dr_loci"]["default"] is True
    assert params["min_qual"]["default"] == 30
    assert params["model"]["default"] == "GTR+G"
    assert params["bootstrap_replicates"]["default"] == 1000
    assert params["fast_mode"]["default"] is False
    assert params["include_h37rv_outgroup"]["default"] is False

    outputs = {item["name"]: item["path"] for item in descriptor["outputs"]}
    assert outputs["shared_mask"] == "results/reference/shared_mask.bed"
    assert outputs["itol_annotations"] == "results/itol/*.itol.txt"
    assert outputs["treefile"] == "results/*.treefile"
    assert outputs["newick"] == "results/*.nwk"
    assert outputs["run"] == "results/run.json"

    example = json.loads(PARAMS_EXAMPLE.read_text(encoding="utf-8"))
    assert example["mask_dr_loci"] is True
    assert example["model"] == "GTR+G"

    # Shared helper scripts referenced via ../iqtree_phylogeny/bin must exist.
    assert (IQTREE_DIR / "bin" / "render_tree.py").is_file()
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
        "quay.io/biocontainers/snp-sites:2.5.1--h577a1d6_7",
        "quay.io/biocontainers/tb-profiler:7.0.1--pyhdfd78af_0",
    ]


def test_main_nf_and_config_enforce_parallel_consensus_ondemand_and_cap():
    config_text = NEXTFLOW_CONFIG.read_text(encoding="utf-8")
    assert re.search(r"plugins\s*\{\s*id\s+'nf-amazon@3\.9\.2'\s*\}", config_text)
    assert "karpenter.sh/capacity-type=on-demand,dap.bgsi.go.id/runtime-pool=cpu-amd64-ondemand" in config_text
    assert "params.iqtree_memory_gb = 32" in config_text
    assert "params.iqtree_max_cpus = 16" in config_text

    nf_text = MAIN_NF.read_text(encoding="utf-8")
    assert "bcftools consensus -f '${ref_fasta}' -H A -m '${shared_mask}' -M N" in nf_text
    assert "bcftools merge" not in nf_text.replace("no bcftools merge", "")
    assert "def is_wgs_vcf_name(" in nf_text
    assert "lower.contains('.delly.')" in nf_text
    assert "lower.contains('.targets.')" in nf_text
    assert "pod nodeSelector: params.on_demand_node_selector" in nf_text
    assert "bounded_iqtree_memory_gb(params.iqtree_memory_gb, task.attempt, 32)" in nf_text
    assert "bounded_iqtree_cpus(params.iqtree_max_cpus, 16)" in nf_text
    assert "-st DNA" in nf_text
    assert "-fconst" in nf_text
    assert "tb-profiler collate" in nf_text
    assert "../iqtree_phylogeny/bin/render_tree.py" in nf_text
    assert nf_text.count("\n    stub:\n") == 6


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
    # [0,5]+[4,10]->[0,10]; PE_PGRS1 [14,20]+rpoB [18,25]+PPE4 [24,30]->[14,30]; extra [95,120]->clamped [95,100]
    assert mask_text == "Chromosome\t0\t10\nChromosome\t14\t30\nChromosome\t95\t100\n"

    stats = json.loads((out_dir / "reference_stats.json").read_text(encoding="utf-8"))
    assert stats["chromosome"] == "Chromosome"
    assert stats["chromosome_length"] == 100
    assert stats["merged_mask_intervals"] == 3
    assert stats["masked_bp"] == 31
    assert stats["mask_dr_loci"] is True
    assert stats["mask_sources"] == {
        "bedmask_intervals": 2,
        "pe_ppe_gene_intervals": 2,
        "dr_loci_intervals": 1,
        "extra_mask_intervals": 1,
    }

    masked_lines = (out_dir / "h37rv.masked.fasta").read_text(encoding="utf-8").splitlines()
    assert masked_lines[0] == ">H37Rv"
    seq = "".join(masked_lines[1:])
    assert len(seq) == 100
    assert seq[0:10] == "N" * 10
    assert seq[10:14] == "GTAC"
    assert seq[14:30] == "N" * 16
    assert seq[95:100] == "N" * 5


def test_build_run_summary_includes_reference_samples_and_itol(tmp_path):
    mod = _load_module(SUMMARY_SCRIPT, "tbphy_summary_test")
    ref_stats = tmp_path / "ref.json"
    ref_stats.write_text(json.dumps({"chromosome": "Chromosome", "masked_bp": 410000}), encoding="utf-8")
    prep_stats = tmp_path / "prep.json"
    prep_stats.write_text(json.dumps({"snp_sites": 5432, "fconst": "700000,1300000,1300000,700000"}), encoding="utf-8")
    plot_stats = tmp_path / "plot.json"
    plot_stats.write_text(json.dumps({"n_taxa": 5, "layout": "rectangular", "show_tip_labels": True, "has_branch_lengths": True, "max_depth": 0.01}), encoding="utf-8")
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
        "version": "0.1.0",
        "analysis_id": "tb-rspi-01",
        "input_mode": "vcf_folder",
        "mask_dr_loci": True,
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
        "--itol-manifest", str(itol_manifest),
        "--output", str(out_file),
    ]) == 0
    summary = json.loads(out_file.read_text(encoding="utf-8"))
    assert summary["pipeline"] == "tb-phylogeny"
    assert summary["bootstrap_replicates"] == 0
    assert summary["n_samples"] == 4
    assert summary["n_taxa"] == 5
    assert summary["samples"] == ["S1", "S2", "S3", "S4"]
    assert summary["outgroup"] == "H37Rv"
    assert summary["reference"]["masked_bp"] == 410000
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
    assert "bcftools consensus" in readme
