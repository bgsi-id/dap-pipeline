"""Contract and hardening tests for pipelines/tbprofiler_profile."""

from __future__ import annotations

import importlib.util
import re
from pathlib import Path

import yaml

PIPELINE_DIR = Path(__file__).resolve().parent
REPO_ROOT = PIPELINE_DIR.parent.parent
MAIN_NF = PIPELINE_DIR / "main.nf"
NEXTFLOW_CONFIG = PIPELINE_DIR / "nextflow.config"
PIPELINE_YAML = PIPELINE_DIR / "pipeline.yaml"
README_MD = PIPELINE_DIR / "README.md"


def _load_script_module(script_path: Path, module_name: str):
    spec = importlib.util.spec_from_file_location(module_name, script_path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_pipeline_descriptor_contract():
    descriptor = yaml.safe_load(PIPELINE_YAML.read_text(encoding="utf-8"))

    assert descriptor["id"] == "tbprofiler-profile"
    assert descriptor["engine"] == "nextflow"
    assert descriptor["entrypoint"] == "main.nf"
    assert descriptor["execution"]["compute_profiles"] == ["standard", "high-memory"]
    assert descriptor["data_input"]["contract"] == "dap-pack-manifest/v1"

    params = {item["name"]: item for item in descriptor["parameters"]}
    assert params["batch_id"]["type"] == "string"
    assert params["batch_id"]["format"] == "identifier"
    assert params["batch_id"]["required"] is True

    outputs = {item["name"]: item["path"] for item in descriptor["outputs"]}
    assert outputs == {
        "bam": "results/*/bam/*.bam",
        "bam_index": "results/*/bam/*.bam.bai",
        "vcf": "results/*/vcf/*.vcf.gz",
        "json": "results/*/results/*.json",
        "csv": "results/*/results/*.csv",
        "txt": "results/*/results/*.txt",
        "run": "results/run.json",
    }


def test_catalog_validation_and_image_discovery():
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
    tb_images = [
        item for item in images if "pipelines/tbprofiler_profile/nextflow.config" in item["sources"]
    ]
    assert len(tb_images) == 1
    assert "tb-profiler:" in tb_images[0]["image_ref"]


def test_nextflow_config_declares_nf_amazon_plugin():
    config_text = NEXTFLOW_CONFIG.read_text(encoding="utf-8")

    assert re.search(r"plugins\s*\{\s*id\s+'nf-amazon@3\.9\.2'\s*\}", config_text)
    assert "params.tbprofiler_image" in config_text


def test_main_nf_emits_required_csv_txt_and_bam_index_and_scales_memory():
    nf_text = MAIN_NF.read_text(encoding="utf-8")

    # --csv and --txt must be passed explicitly so reports are never silently omitted
    assert "--csv" in nf_text
    assert "--txt" in nf_text
    assert "path('results/*.csv'), emit: csv" in nf_text
    assert "path('results/*.txt'), emit: txt" in nf_text
    assert "optional: true" not in nf_text

    # BAM index must be ensured and emitted
    assert "path('bam/*.bam.bai'), emit: bam_index" in nf_text
    assert "samtools index" in nf_text

    # 4 CPUs with attempt-scaled memory prevents samtools sort OOMKill at 8GB/8CPU
    assert "cpus 4" in nf_text
    assert "memory { 12.GB * task.attempt }" in nf_text


def test_main_nf_hardens_sanitization_checksums_staging_and_json():
    nf_text = MAIN_NF.read_text(encoding="utf-8")

    # Strict identifier regex blocking leading dot/hyphen and '..' traversal
    assert "/^[A-Za-z0-9][A-Za-z0-9._-]{0,127}$/" in nf_text
    assert "text.contains('..')" in nf_text

    # Upfront output URI validation and trailing slash normalization
    assert "def normalize_output_uri(" in nf_text
    assert "normalize_output_uri(params.dap_output_uri)" in nf_text

    # SHA-256 checksum validation supporting optional sha256: prefix
    assert "def normalize_sha256(" in nf_text
    assert "lower.startsWith('sha256:')" in nf_text
    assert "/^[0-9a-f]{64}$/" in nf_text

    # Isolated R1/R2 staging directories prevent identical-basename Nextflow collisions
    assert "path(reads_r1, stageAs: 'input_r1/*')" in nf_text
    assert "path(reads_r2, stageAs: 'input_r2/*')" in nf_text
    assert "def validate_staged_filename(" in nf_text

    # Safe structured JSON serialization (no unquoted shell heredoc)
    assert "<<JSON" not in nf_text
    assert "groovy.json.JsonOutput.toJson(" in nf_text
    assert "base64 -d > results/run.json" in nf_text


def test_main_nf_resolves_source_alias_with_deterministic_disambiguation():
    nf_text = MAIN_NF.read_text(encoding="utf-8")

    assert "sample.source_alias" in nf_text
    assert "sample.display_name" in nf_text
    assert "def sanitize_sample_label(" in nf_text
    assert "def assign_sample_labels(" in nf_text
    assert "def short_id_hash(" in nf_text
    assert "sample_map:" in nf_text
    assert ".collect(flat: false)" in nf_text


def test_main_nf_provides_stub_blocks_for_dry_runs():
    nf_text = MAIN_NF.read_text(encoding="utf-8")

    assert nf_text.count("\n    stub:\n") == 2


def test_readme_matches_hardened_contract():
    readme = README_MD.read_text(encoding="utf-8")

    assert "tb-profiler_image" not in readme
    assert "tbprofiler_image" in readme
    assert "nf-amazon@3.9.2" in readme
    assert "--csv --txt" in readme
    assert "bam/*.bam.bai" in readme
    assert "sample_map" in readme
