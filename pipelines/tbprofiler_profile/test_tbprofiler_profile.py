"""Contract, hardening, dual-version, and summary tests for pipelines/tbprofiler_profile."""

from __future__ import annotations

import ast
import base64
import csv
import importlib.util
import json
import re
from pathlib import Path

import yaml

PIPELINE_DIR = Path(__file__).resolve().parent
REPO_ROOT = PIPELINE_DIR.parent.parent
MAIN_NF = PIPELINE_DIR / "main.nf"
NEXTFLOW_CONFIG = PIPELINE_DIR / "nextflow.config"
PIPELINE_YAML = PIPELINE_DIR / "pipeline.yaml"
PARAMS_EXAMPLE = PIPELINE_DIR / "params.example.json"
README_MD = PIPELINE_DIR / "README.md"
SUMMARY_SCRIPT = PIPELINE_DIR / "bin" / "build_run_summary.py"


def _load_script_module(script_path: Path, module_name: str):
    spec = importlib.util.spec_from_file_location(module_name, script_path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_pipeline_descriptor_contract():
    descriptor = yaml.safe_load(PIPELINE_YAML.read_text(encoding="utf-8"))

    assert descriptor["id"] == "tbprofiler-profile"
    assert descriptor["version"] == "0.5.1"
    assert descriptor["engine"] == "nextflow"
    assert descriptor["entrypoint"] == "main.nf"
    assert descriptor["execution"]["compute_profiles"] == ["standard", "high-memory"]
    assert descriptor["data_input"]["contract"] == "dap-pack-manifest/v1"
    assert descriptor["data_input"]["allow_project_files_only"] is True

    file_inputs = {item["id"]: item for item in descriptor["data_input"]["file_inputs"]}
    assert file_inputs["reads_r1"]["parameter"] == "reads_r1_uri"
    assert file_inputs["reads_r1"]["required"] is True
    assert file_inputs["reads_r1"]["extensions"] == [".fastq.gz", ".fq.gz", ".fastq", ".fq"]
    assert file_inputs["reads_r2"]["parameter"] == "reads_r2_uri"
    assert file_inputs["reads_r2"]["required"] is False
    assert file_inputs["reads_r2"]["extensions"] == [".fastq.gz", ".fq.gz", ".fastq", ".fq"]

    params = {item["name"]: item for item in descriptor["parameters"]}
    assert params["batch_id"]["type"] == "string"
    assert params["batch_id"]["format"] == "identifier"
    assert params["batch_id"]["required"] is True

    assert params["sample_name"]["type"] == "string"
    assert params["sample_name"]["format"] == "identifier"
    assert params["sample_name"]["required"] is False

    assert params["tbprofiler_version"]["type"] == "select"
    assert params["tbprofiler_version"]["options"] == ["latest", "legacy"]
    assert params["tbprofiler_version"]["default"] == "latest"

    assert params["platform"]["type"] == "select"
    assert params["platform"]["options"] == ["illumina", "nanopore", "pacbio"]
    assert params["platform"]["default"] == "illumina"

    assert params["call_whole_genome"]["type"] == "boolean"
    assert params["call_whole_genome"]["default"] is True
    assert params["call_whole_genome"]["required"] is False

    assert params["min_depth"]["type"] == "integer"
    assert params["min_depth"]["default"] == 10
    assert params["min_depth"]["advanced"] is True

    assert params["generate_itol"]["type"] == "boolean"
    assert params["generate_itol"]["default"] is True
    assert params["generate_itol"]["required"] is False

    outputs = {item["name"]: item["path"] for item in descriptor["outputs"]}
    assert outputs == {
        "bam": "results/*/bam/*.bam",
        "bam_index": "results/*/bam/*.bam.bai",
        "lowcov_bed": "results/*/coverage/*.lowcov.bed.gz",
        "coverage_stats": "results/*/coverage/*.coverage_stats.json",
        "vcf": "results/*/vcf/*.vcf.gz",
        "json": "results/*/results/*.json",
        "csv": "results/*/results/*.csv",
        "txt": "results/*/results/*.txt",
        "collated_csv": "results/tbprofiler.csv",
        "collated_txt": "results/tbprofiler.txt",
        "collated_variants_csv": "results/tbprofiler.variants.csv",
        "collated_variants_txt": "results/tbprofiler.variants.txt",
        "itol_annotations": "results/itol/*.itol.txt",
        "qc_summary": "results/qc_summary.csv",
        "run": "results/run.json",
    }

    example = json.loads(PARAMS_EXAMPLE.read_text(encoding="utf-8"))
    assert example["tbprofiler_version"] == "latest"
    assert example["platform"] == "illumina"
    assert example["call_whole_genome"] is True
    assert example["generate_itol"] is True
    assert example["min_depth"] == 10


def test_catalog_validation_and_dual_image_discovery():
    validate_mod = _load_script_module(
        REPO_ROOT / ".github" / "scripts" / "validate_catalog.py",
        "validate_catalog_tbprofiler_test",
    )
    errors, _infos = validate_mod.validate(REPO_ROOT)
    assert errors == []

    images_mod = _load_script_module(
        REPO_ROOT / ".github" / "scripts" / "list_images.py",
        "list_images_tbprofiler_test",
    )
    images, _skipped, img_errors = images_mod.discover(REPO_ROOT)
    assert img_errors == []
    tb_refs = sorted(
        item["image_ref"]
        for item in images
        if "pipelines/tbprofiler_profile/nextflow.config" in item["sources"]
    )
    assert tb_refs == [
        "quay.io/biocontainers/tb-profiler:3.0.8--pypyh5e36f6f_0",
        "quay.io/biocontainers/tb-profiler:7.0.1--pyhdfd78af_0",
    ]


def test_nextflow_config_declares_nf_amazon_and_both_images():
    config_text = NEXTFLOW_CONFIG.read_text(encoding="utf-8")

    assert re.search(r"plugins\s*\{\s*id\s+'nf-amazon@3\.9\.2'\s*\}", config_text)
    assert "version = '0.5.1'" in config_text
    assert "params.tbprofiler_image = 'quay.io/biocontainers/tb-profiler:7.0.1--pyhdfd78af_0'" in config_text
    assert "params.tbprofiler_legacy_image = 'quay.io/biocontainers/tb-profiler:3.0.8--pypyh5e36f6f_0'" in config_text


def test_main_nf_supports_dual_version_platform_efficiency_and_collate():
    nf_text = MAIN_NF.read_text(encoding="utf-8")

    # Dual version & platform routing and guardrails
    assert "def resolve_version_profile(" in nf_text
    assert "def resolve_platform(" in nf_text
    assert "def resolve_bool(" in nf_text
    assert "def resolve_min_depth(" in nf_text
    assert "def selected_tbprofiler_image(" in nf_text
    assert "def resolve_input_records(" in nf_text
    assert "def discover_fastq_folder(" in nf_text
    assert "def classify_illumina_mate(" in nf_text
    assert "def derive_sample_name_from_uri(" in nf_text
    assert "params.fastq_dir_uri = null" in nf_text
    assert "params.reads_r1_uri = null" in nf_text
    assert "params.reads_r2_uri = null" in nf_text
    assert "params.sample_name = null" in nf_text
    assert "params.call_whole_genome = true" in nf_text
    assert "params.generate_itol = true" in nf_text
    assert "params.min_depth = 10" in nf_text
    assert "Supply only one of dap_input_manifest, fastq_dir_uri, or reads_r1_uri" in nf_text
    assert "One of dap_input_manifest, fastq_dir_uri, or reads_r1_uri is required" in nf_text
    assert "reads_r2_uri requires reads_r1_uri" in nf_text
    assert "container { selected_tbprofiler_image(version_profile) }" in nf_text
    assert "versionProfile == 'legacy' && plat == 'pacbio'" in nf_text
    assert "callWholeGenome && versionProfile == 'legacy'" in nf_text
    assert "platform in ['nanopore', 'pacbio']" in nf_text

    # Efficiency & resilience on latest: dynamic --ram, local --temp, ONT bcftools caller, delly recovery, WGS mode
    assert "--platform '${platform}'" in nf_text
    assert "def wgs_flag = call_whole_genome ? '--call_whole_genome' : ''" in nf_text
    assert nf_text.count("${wgs_flag}") == 2
    assert "def caller_flag = (version_profile == 'latest' && platform == 'nanopore') ? '--caller bcftools' : ''" in nf_text
    assert nf_text.count("${caller_flag}") == 2
    assert "def matched = files(pattern)" in nf_text
    assert "--ram ${ram_gb}" in nf_text
    assert '--temp "\\${TB_TMP}"' in nf_text
    assert 'grep -q "Delly failed, skipping" profile.log' in nf_text
    assert "--no_delly" in nf_text

    # Mandatory CSV/TXT, BAM index, and low-coverage BED outputs on TBPROFILER_PROFILE
    assert "--csv" in nf_text
    assert "--txt" in nf_text
    assert "path('results/*.csv'), emit: csv" in nf_text
    assert "path('results/*.txt'), emit: txt" in nf_text
    assert "path('bam/*.bam.bai'), emit: bam_index" in nf_text
    assert "path('coverage/*.lowcov.bed.gz'), emit: lowcov_bed" in nf_text
    assert "path('coverage/*.coverage_stats.json'), emit: coverage_stats" in nf_text
    assert "samtools index" in nf_text
    assert "samtools depth -aa" in nf_text
    assert "cpus 4" in nf_text
    assert "memory { 12.GB * task.attempt }" in nf_text

    # Cohort collate on latest + optional iTOL annotations + staged summary builder script
    assert "def itol_flag = generate_itol ? '--itol' : ''" in nf_text
    assert "tb-profiler collate --prefix tbprofiler --dir input_results --format txt --temp \"\\${TB_TMP}\" ${itol_flag}" in nf_text
    assert "tb-profiler collate --prefix tbprofiler --dir input_results --format csv" in nf_text
    assert "path 'results/itol/*.itol.txt', optional: true, emit: itol_annotations" in nf_text
    assert "--coverage-dir input_coverage" in nf_text
    assert "test -s results/tbprofiler.csv" in nf_text
    assert "test -s results/tbprofiler.txt" in nf_text
    assert "bin/build_run_summary.py" in nf_text


def test_main_nf_hardens_sanitization_checksums_staging_and_aliases():
    nf_text = MAIN_NF.read_text(encoding="utf-8")

    assert "/^[A-Za-z0-9][A-Za-z0-9._-]{0,127}$/" in nf_text
    assert "text.contains('..')" in nf_text
    assert "def normalize_output_uri(" in nf_text
    assert "def normalize_sha256(" in nf_text
    assert "lower.startsWith('sha256:')" in nf_text
    assert "/^[0-9a-f]{64}$/" in nf_text
    assert "path(reads_r1, stageAs: 'input_r1/*')" in nf_text
    assert "path(reads_r2, stageAs: 'input_r2/*')" in nf_text
    assert "def validate_staged_filename(" in nf_text
    assert "sample.source_alias" in nf_text
    assert "def assign_sample_labels(" in nf_text
    assert "def short_id_hash(" in nf_text
    assert ".collect(flat: false)" in nf_text
    assert nf_text.count("\n    stub:\n") == 2


def test_build_run_summary_extracts_v7_latest_metadata_and_sorts_samples(tmp_path):
    summary_mod = _load_script_module(SUMMARY_SCRIPT, "build_run_summary_v7_test")
    results_dir = tmp_path / "input_results"
    results_dir.mkdir()

    (results_dir / "RSPI_ONT_01.results.json").write_text(
        json.dumps(
            {
                "id": "RSPI_ONT_01",
                "drtype": "MDR-TB",
                "main_lineage": "lineage2",
                "sub_lineage": "lineage2.2.1",
                "pipeline": {
                    "software_version": "7.0.1",
                    "db_version": {"name": "who_v3", "commit": "618cf0ff"},
                },
            }
        ),
        encoding="utf-8",
    )
    (results_dir / "RS_PERSAHABATAN_01.results.json").write_text(
        json.dumps(
            {
                "id": "RS_PERSAHABATAN_01",
                "drtype": "Susceptible",
                "main_lineage": "lineage4",
                "sub_lineage": "lineage4.3",
                "pipeline": {
                    "software_version": "7.0.1",
                    "db_version": {"name": "who_v3", "commit": "618cf0ff"},
                },
            }
        ),
        encoding="utf-8",
    )

    meta = {
        "batch_id": "tb-batch-2026",
        "input_mode": "project_files",
        "version_profile": "latest",
        "platform": "nanopore",
        "call_whole_genome": True,
        "generate_itol": True,
        "collated": True,
        "collated_files": ["results/tbprofiler.txt", "results/tbprofiler.csv"],
        "sample_records": [
            {"sample_id": "uuid-2", "sample_label": "RS_PERSAHABATAN_01"},
            {"sample_id": "uuid-1", "sample_label": "RSPI_ONT_01"},
        ],
    }
    meta_b64 = base64.b64encode(json.dumps(meta).encode("utf-8")).decode("ascii")
    out_file = tmp_path / "results" / "run.json"

    rc = summary_mod.main(
        ["--meta-b64", meta_b64, "--results-dir", str(results_dir), "--output", str(out_file)]
    )
    assert rc == 0

    report = json.loads(out_file.read_text(encoding="utf-8"))
    assert report["pipeline"] == "tbprofiler-profile"
    assert report["batch_id"] == "tb-batch-2026"
    assert report["input_mode"] == "project_files"
    assert report["tbprofiler_version_profile"] == "latest"
    assert report["platform"] == "nanopore"
    assert report["call_whole_genome"] is True
    assert report["generate_itol"] is True
    assert report["tbprofiler_version"] == "7.0.1"
    assert report["db_version"] == {"name": "who_v3", "commit": "618cf0ff"}
    assert report["collated"] is True
    assert report["collated_files"] == ["results/tbprofiler.csv", "results/tbprofiler.txt"]
    assert report["samples"] == ["RSPI_ONT_01", "RS_PERSAHABATAN_01"]
    assert report["sample_map"] == {
        "RSPI_ONT_01": "uuid-1",
        "RS_PERSAHABATAN_01": "uuid-2",
    }
    rspi = report["sample_summaries"]["RSPI_ONT_01"]
    assert rspi["sample_id"] == "uuid-1"
    assert rspi["drtype"] == "MDR-TB"
    assert rspi["reported_drtype"] == "MDR-TB"
    assert rspi["main_lineage"] == "lineage2"
    assert rspi["sub_lineage"] == "lineage2.2.1"
    assert rspi["qc_status"] == "UNKNOWN"
    assert report["qc_summary"] == {"pass": 0, "warn": 0, "fail": 0, "unknown": 2}


def test_build_run_summary_extracts_v3_legacy_metadata(tmp_path):
    summary_mod = _load_script_module(SUMMARY_SCRIPT, "build_run_summary_v3_test")
    results_dir = tmp_path / "input_results"
    results_dir.mkdir()

    (results_dir / "LEGACY_01.results.json").write_text(
        json.dumps(
            {
                "id": "LEGACY_01",
                "drtype": "Susceptible",
                "main_lin": "lineage1",
                "sublin": "lineage1.1",
                "tbprofiler_version": "3.0.8",
                "db_version": {"name": "tbdb", "commit": "a2a234b"},
            }
        ),
        encoding="utf-8",
    )

    meta = {
        "batch_id": "legacy-check",
        "version_profile": "legacy",
        "platform": "illumina",
        "collated": False,
        "collated_files": [],
        "sample_records": [{"sample_id": "uuid-legacy", "sample_label": "LEGACY_01"}],
    }
    report = summary_mod.build_summary(meta, results_dir)

    assert report["tbprofiler_version_profile"] == "legacy"
    assert report["input_mode"] == "pack_manifest"
    assert report["call_whole_genome"] is False
    assert report["generate_itol"] is False
    assert report["tbprofiler_version"] == "3.0.8"
    assert report["db_version"] == {"name": "tbdb", "commit": "a2a234b"}
    assert report["collated"] is False
    legacy = report["sample_summaries"]["LEGACY_01"]
    assert legacy["sample_id"] == "uuid-legacy"
    assert legacy["drtype"] == "Susceptible"
    assert legacy["reported_drtype"] == "Susceptible"
    assert legacy["main_lineage"] == "lineage1"
    assert legacy["sub_lineage"] == "lineage1.1"
    assert legacy["qc_status"] == "UNKNOWN"
    assert report["qc_summary"] == {"pass": 0, "warn": 0, "fail": 0, "unknown": 1}


def test_build_run_summary_flags_low_coverage_and_writes_qc_csv(tmp_path):
    summary_mod = _load_script_module(SUMMARY_SCRIPT, "build_run_summary_qc_test")
    results_dir = tmp_path / "input_results"
    results_dir.mkdir()

    for label, drtype in (
        ("EMPTY_01", "Susceptible"),
        ("LOW_02", "Susceptible"),
        ("WARN_03", "Susceptible"),
        ("OK_04", "MDR-TB"),
    ):
        (results_dir / f"{label}.results.json").write_text(
            json.dumps({"id": label, "drtype": drtype, "main_lineage": "lineage2"}),
            encoding="utf-8",
        )
    # Missing id exercises filename suffix stripping without str.removesuffix
    (results_dir / "FALLBACK_05.results.json").write_text(
        json.dumps(
            {
                "drtype": "Susceptible",
                "qc": {
                    "num_reads_mapped": 0,
                    "percent_reads_mapped": 0.0,
                    "target_qc": [{"median_depth": 0}, {"median_depth": 0}],
                },
            }
        ),
        encoding="utf-8",
    )

    collated_csv = tmp_path / "tbprofiler.csv"
    collated_csv.write_text(
        "sample,target_median_depth,pct_reads_mapped,num_reads_mapped\n"
        "EMPTY_01,0.0,0.0,0\n"
        "LOW_02,5.2,40.0,1200\n"
        "WARN_03,18.5,85.0,50000\n"
        "OK_04,62.0,98.4,250000\n",
        encoding="utf-8",
    )

    meta = {
        "batch_id": "qc-check",
        "version_profile": "latest",
        "platform": "illumina",
        "collated": True,
        "collated_files": ["results/tbprofiler.csv"],
        "sample_records": [
            {"sample_id": f"id-{i}", "sample_label": lbl}
            for i, lbl in enumerate(("EMPTY_01", "LOW_02", "WARN_03", "OK_04", "FALLBACK_05"), 1)
        ],
    }
    meta_b64 = base64.b64encode(json.dumps(meta).encode("utf-8")).decode("ascii")
    out_json = tmp_path / "results" / "run.json"
    out_csv = tmp_path / "results" / "qc_summary.csv"

    assert (
        summary_mod.main(
            [
                "--meta-b64",
                meta_b64,
                "--results-dir",
                str(results_dir),
                "--collated-csv",
                str(collated_csv),
                "--qc-csv",
                str(out_csv),
                "--output",
                str(out_json),
            ]
        )
        == 0
    )

    report = json.loads(out_json.read_text(encoding="utf-8"))
    assert report["qc_summary"] == {"pass": 1, "warn": 1, "fail": 3, "unknown": 0}
    assert report["sample_summaries"]["EMPTY_01"]["drtype"] == "Susceptible"
    assert (
        report["sample_summaries"]["EMPTY_01"]["reported_drtype"]
        == "QC_FAIL (unreliable - raw: Susceptible)"
    )
    assert report["sample_summaries"]["LOW_02"]["qc_status"] == "FAIL"
    assert report["sample_summaries"]["WARN_03"]["qc_status"] == "WARN"
    assert report["sample_summaries"]["OK_04"]["qc_status"] == "PASS"
    assert report["sample_summaries"]["FALLBACK_05"]["qc_status"] == "FAIL"

    with out_csv.open("r", encoding="utf-8", newline="") as handle:
        rows = {row["sample"]: row for row in csv.DictReader(handle)}
    assert set(rows.keys()) == {"EMPTY_01", "LOW_02", "WARN_03", "OK_04", "FALLBACK_05"}
    assert rows["EMPTY_01"]["qc_status"] == "FAIL"
    assert "Do not interpret" in rows["EMPTY_01"]["qc_note"]
    assert rows["OK_04"]["target_median_depth"] == "62.00"


def test_build_run_summary_is_python_36_compatible():
    source = SUMMARY_SCRIPT.read_text(encoding="utf-8")
    tree = ast.parse(source, filename=str(SUMMARY_SCRIPT), feature_version=(3, 6))
    attrs = {node.attr for node in ast.walk(tree) if isinstance(node, ast.Attribute)}
    assert "removesuffix" not in attrs
    assert "removeprefix" not in attrs
    assert not any(
        isinstance(node, ast.ImportFrom) and node.module == "__future__"
        for node in ast.walk(tree)
    )


def test_build_run_summary_merges_coverage_dir_metrics(tmp_path):
    summary_mod = _load_script_module(SUMMARY_SCRIPT, "build_run_summary_cov_test")
    results_dir = tmp_path / "input_results"
    results_dir.mkdir()
    coverage_dir = tmp_path / "input_coverage"
    coverage_dir.mkdir()

    (results_dir / "RSPI_01.results.json").write_text(
        json.dumps({"id": "RSPI_01", "drtype": "Susceptible", "main_lineage": "lineage2"}),
        encoding="utf-8",
    )
    (coverage_dir / "RSPI_01.coverage_stats.json").write_text(
        json.dumps(
            {
                "sample_label": "RSPI_01",
                "min_depth": 10,
                "genome_length": 4411532,
                "covered_ge_min_depth_bp": 4300000,
                "lowcov_bp": 111532,
                "breadth_ge_min_depth_pct": 97.4718,
                "mean_depth": 52.34,
            }
        ),
        encoding="utf-8",
    )
    collated_csv = tmp_path / "tbprofiler.csv"
    collated_csv.write_text(
        "sample,target_median_depth,pct_reads_mapped,num_reads_mapped\nRSPI_01,55.0,99.1,180000\n",
        encoding="utf-8",
    )
    meta = {
        "batch_id": "cov-batch",
        "version_profile": "latest",
        "platform": "nanopore",
        "input_mode": "fastq_folder",
        "call_whole_genome": True,
        "generate_itol": True,
        "min_depth": 10,
        "sample_records": [{"sample_id": "s3://b/RSPI_01.fq.gz", "sample_label": "RSPI_01"}],
    }
    out_json = tmp_path / "results" / "run.json"
    out_csv = tmp_path / "results" / "qc_summary.csv"
    rc = summary_mod.main(
        [
            "--meta-b64",
            base64.b64encode(json.dumps(meta).encode("utf-8")).decode("ascii"),
            "--results-dir",
            str(results_dir),
            "--coverage-dir",
            str(coverage_dir),
            "--collated-csv",
            str(collated_csv),
            "--qc-csv",
            str(out_csv),
            "--output",
            str(out_json),
        ]
    )
    assert rc == 0
    report = json.loads(out_json.read_text(encoding="utf-8"))
    assert report["input_mode"] == "fastq_folder"
    assert report["min_depth"] == 10
    sample = report["sample_summaries"]["RSPI_01"]
    assert sample["genome_breadth_10x_pct"] == 97.4718
    assert sample["genome_mean_depth"] == 52.34
    assert sample["lowcov_bp"] == 111532
    with out_csv.open("r", encoding="utf-8", newline="") as handle:
        rows = {row["sample"]: row for row in csv.DictReader(handle)}
    assert rows["RSPI_01"]["genome_breadth_10x_pct"] == "97.47"
    assert rows["RSPI_01"]["genome_mean_depth"] == "52.34"


def test_readme_documents_dual_versions_platforms_and_collate():
    readme = README_MD.read_text(encoding="utf-8")

    assert "tb-profiler_image" not in readme
    assert "tbprofiler_image" in readme
    assert "tbprofiler_legacy_image" in readme
    assert "nf-amazon@3.9.2" in readme
    assert "who v3" in readme.lower()
    assert "tb-profiler collate" in readme
    assert "illumina" in readme.lower()
    assert "nanopore" in readme.lower()
    assert "bam/*.bam.bai" in readme
    assert "sample_map" in readme
    assert "reads_r1_uri" in readme
    assert "reads_r2_uri" in readme
    assert "fastq_dir_uri" in readme
    assert "lowcov.bed.gz" in readme
    assert "call_whole_genome" in readme
    assert "generate_itol" in readme
