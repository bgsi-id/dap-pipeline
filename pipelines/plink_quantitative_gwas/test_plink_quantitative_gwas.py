"""Unit and contract tests for the quantitative PLINK2 GWAS pipeline."""
from __future__ import annotations

import contextlib
import csv
import importlib.util
import io
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path
from types import ModuleType, SimpleNamespace

import pytest
import yaml

PIPELINE_DIR = Path(__file__).parent
PREPARE_SCRIPT = PIPELINE_DIR / "bin" / "prepare_phenotype.py"
COLLECT_SCRIPT = PIPELINE_DIR / "bin" / "collect_results.py"
PNG_MAGIC = b"\x89PNG\r\n\x1a\n"
HAS_MATPLOTLIB = importlib.util.find_spec("matplotlib") is not None
PLINK2_BIN = shutil.which("plink2")
HAS_PLINK2 = PLINK2_BIN is not None

CHROM_COL = "#CHROM"
PHENOTYPE_TSV = "phenotype.tsv"
METRICS_TSV = "phenotype-metrics.tsv"
KEEP_TXT = "keep.txt"
PROVENANCE_JSON = "provenance.json"
SUMMARY_JSON = "gwas_bmi_01.summary.json"
IID_BMI_HEADER = "IID\tBMI"


def _load_bin_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


PREPARE_MOD = _load_bin_module(PREPARE_SCRIPT, "plink_qt_prepare_phenotype")
COLLECT_MOD = _load_bin_module(COLLECT_SCRIPT, "plink_qt_collect_results")


def _invoke_main(module, argv: list[str]) -> SimpleNamespace:
    stdout_buf = io.StringIO()
    stderr_buf = io.StringIO()
    with contextlib.redirect_stdout(stdout_buf), contextlib.redirect_stderr(stderr_buf):
        try:
            rc = module.main(argv)
        except SystemExit as exc:
            rc = exc.code if isinstance(exc.code, int) else 1
    return SimpleNamespace(
        returncode=int(rc),
        stdout=stdout_buf.getvalue(),
        stderr=stderr_buf.getvalue(),
    )


def _make_v2_manifest(samples: list[str], cohort_key: str = "cohort") -> dict:
    return {
        "schema": "urn:bgsi:dap:resolved-inputs:2",
        "manifest_sha256": "abc123def456",
        "dataset": {
            "id": "bgsi-demo",
            "release_id": "rel-001",
            "release_version": "2026.12",
            "manifest_sha256": "relsha789",
        },
        "cohorts": {
            cohort_key: {
                "pack_id": "pack-001",
                "version_id": "ver-001",
                "receipt_sha256": "rcpt999",
                "samples": samples,
            }
        },
        "release_assets": [
            {"role": "pvcf", "access_uri": "s3://bucket/release/cohort.vcf.gz"},
            {"role": "pvcf_index", "access_uri": "s3://bucket/release/cohort.vcf.gz.tbi"},
        ],
    }


def _run_prepare(
    tmp_path: Path,
    pheno_text: str,
    samples: list[str],
    *,
    filename: str = "pheno.tsv",
    sample_id_col: str = "IID",
    trait_col: str = "BMI",
    manifest: dict | None = None,
) -> tuple[SimpleNamespace, Path]:
    pheno_path = tmp_path / filename
    pheno_path.write_bytes(pheno_text.encode("utf-8"))
    manifest_path = tmp_path / "resolved-inputs.json"
    manifest_path.write_text(
        json.dumps(manifest if manifest is not None else _make_v2_manifest(samples)),
        encoding="utf-8",
    )
    out_dir = tmp_path / "prepared"
    argv = [
        "--phenotypes",
        str(pheno_path),
        "--manifest",
        str(manifest_path),
        "--sample-id-column",
        sample_id_col,
        "--phenotype-column",
        trait_col,
        "--cohort-id",
        "gwas_bmi_01",
        "--out-dir",
        str(out_dir),
    ]
    done = _invoke_main(PREPARE_MOD, argv)
    return done, out_dir


def _read_kv_tsv(path: Path) -> dict[str, str]:
    with path.open(encoding="utf-8", newline="") as handle:
        return {row[0]: row[1] for row in csv.reader(handle, delimiter="\t") if len(row) >= 2}


def _sample_ids(n: int = 25, prefix: str = "BGSI_") -> list[str]:
    return [f"{prefix}{i:04d}" for i in range(1, n + 1)]


# ---------------------------------------------------------------------------
# prepare_phenotype.py tests
# ---------------------------------------------------------------------------


def test_prepare_handles_space_delimited_phen_with_plink_header_and_underscores(tmp_path):
    samples = _sample_ids(25)
    lines = ["#IID   BMI   AGE"]
    for idx, sid in enumerate(samples):
        lines.append(f"{sid}   {20.0 + idx * 0.5:.2f}   {30 + idx}")
    lines.append("")  # trailing blank line

    done, out_dir = _run_prepare(
        tmp_path, "\n".join(lines) + "\n", samples, filename="hospital.phen"
    )

    assert done.returncode == 0, done.stderr
    pheno_lines = (out_dir / PHENOTYPE_TSV).read_text(encoding="utf-8").splitlines()
    assert pheno_lines[0] == "#FID\tIID\tPHENO1"
    assert len(pheno_lines) == 26
    assert pheno_lines[1] == "BGSI_0001\tBGSI_0001\t20"

    keep_lines = (out_dir / KEEP_TXT).read_text(encoding="utf-8").splitlines()
    assert keep_lines[0] == "#FID\tIID"
    assert len(keep_lines) == 26
    assert keep_lines[1] == "BGSI_0001\tBGSI_0001"

    metrics = _read_kv_tsv(out_dir / METRICS_TSV)
    assert metrics["cohort_samples"] == "25"
    assert metrics["samples_with_phenotype"] == "25"
    assert metrics["phenotype_missing_rows"] == "0"
    assert metrics["phenotype_unmatched_to_cohort"] == "0"

    provenance = json.loads((out_dir / PROVENANCE_JSON).read_text(encoding="utf-8"))
    assert provenance["analysis_id"] == "gwas_bmi_01"
    assert provenance["manifest_sha256"] == "abc123def456"
    assert provenance["cohort"]["pack_id"] == "pack-001"
    assert provenance["cohort"]["cohort_sample_count"] == 25
    assert provenance["cohort"]["phenotyped_sample_count"] == 25
    # Individual sample IDs must not leak into summary provenance.
    assert "BGSI_0001" not in json.dumps(provenance)


def test_prepare_handles_utf8_bom_semicolon_excel_crlf_and_plink_missing_minus_nine(tmp_path):
    samples = _sample_ids(26)
    overrides = {0: "-9", 1: "NA", 2: "-2.5", 3: "-9.12"}
    lines = ["## exported from hospital SIMRS Excel", "#FID;IID;HbA1c_delta"]
    for idx, sid in enumerate(samples):
        val = overrides.get(idx, f"{5.0 + idx * 0.25:.2f}")
        lines.append(f"0;{sid};{val}")
    lines.extend(["", "   "])  # trailing blank lines
    raw_text = "\ufeff" + "\r\n".join(lines) + "\r\n"

    done, out_dir = _run_prepare(
        tmp_path,
        raw_text,
        samples,
        filename="excel_export.csv",
        trait_col="HbA1c_delta",
    )

    assert done.returncode == 0, done.stderr
    rows = (out_dir / PHENOTYPE_TSV).read_text(encoding="utf-8").splitlines()[1:]
    parsed = {line.split("\t")[1]: float(line.split("\t")[2]) for line in rows}
    assert "BGSI_0001" not in parsed  # -9 skipped
    assert "BGSI_0002" not in parsed  # NA skipped
    assert parsed["BGSI_0003"] == pytest.approx(-2.5)
    assert parsed["BGSI_0004"] == pytest.approx(-9.12)
    assert len(parsed) == 24

    metrics = _read_kv_tsv(out_dir / METRICS_TSV)
    assert metrics["phenotype_missing_rows"] == "2"
    assert metrics["samples_with_phenotype"] == "24"


def test_prepare_intersects_with_approved_cohort_and_excludes_outsiders(tmp_path):
    cohort = _sample_ids(22)
    outsiders = ["OUTSIDE_0001", "OUTSIDE_0002", "OUTSIDE_0003"]
    lines = ["IID,BMI"]
    for idx, sid in enumerate(cohort + outsiders):
        lines.append(f"{sid},{21.0 + idx * 0.3:.2f}")

    done, out_dir = _run_prepare(tmp_path, "\n".join(lines) + "\n", cohort, filename="bmi.csv")

    assert done.returncode == 0, done.stderr
    keep_text = (out_dir / KEEP_TXT).read_text(encoding="utf-8")
    for sid in outsiders:
        assert sid not in keep_text
    metrics = _read_kv_tsv(out_dir / METRICS_TSV)
    assert metrics["samples_with_phenotype"] == "22"
    assert metrics["phenotype_unmatched_to_cohort"] == "3"


def test_prepare_accepts_hash_prefixed_sample_id_parameter(tmp_path):
    samples = _sample_ids(22)
    lines = ["#IID\tBMI"] + [f"{sid}\t{20 + i}" for i, sid in enumerate(samples)]

    done, _ = _run_prepare(
        tmp_path, "\n".join(lines) + "\n", samples, sample_id_col="#IID"
    )
    assert done.returncode == 0, done.stderr


def test_prepare_reports_unmatched_ids_clearly_when_overlap_below_minimum(tmp_path):
    cohort = _sample_ids(25, prefix="BGSI_")
    wrong_ids = _sample_ids(25, prefix="HOSP_")
    lines = [IID_BMI_HEADER] + [f"{sid}\t{22 + i * 0.4:.2f}" for i, sid in enumerate(wrong_ids)]

    done, _ = _run_prepare(tmp_path, "\n".join(lines) + "\n", cohort)

    assert done.returncode != 0
    assert "HOSP_0001" in done.stderr
    assert "BGSI_0001" in done.stderr
    assert "matched" in done.stderr.lower()


def test_prepare_rejects_duplicate_sample_ids_and_non_numeric_values(tmp_path):
    samples = _sample_ids(25)
    dup_lines = [IID_BMI_HEADER, f"{samples[0]}\t21.5", f"{samples[0]}\t22.0"] + [
        f"{sid}\t{20 + i}" for i, sid in enumerate(samples[1:])
    ]
    done_dup, _ = _run_prepare(tmp_path, "\n".join(dup_lines) + "\n", samples)
    assert done_dup.returncode != 0
    assert "duplicate" in done_dup.stderr.lower()

    bad_lines = [IID_BMI_HEADER, f"{samples[0]}\thigh"] + [
        f"{sid}\t{20 + i}" for i, sid in enumerate(samples[1:])
    ]
    done_bad, _ = _run_prepare(tmp_path, "\n".join(bad_lines) + "\n", samples)
    assert done_bad.returncode != 0
    assert "numeric" in done_bad.stderr.lower()


def test_prepare_rejects_low_variance_and_multi_cohort_manifest(tmp_path):
    samples = _sample_ids(25)
    binary_lines = [IID_BMI_HEADER] + [
        f"{sid}\t{1 if i % 2 == 0 else 2}" for i, sid in enumerate(samples)
    ]
    done_bin, _ = _run_prepare(tmp_path, "\n".join(binary_lines) + "\n", samples)
    assert done_bin.returncode != 0
    assert "distinct" in done_bin.stderr.lower()

    multi_manifest = _make_v2_manifest(samples[:12], cohort_key="control")
    multi_manifest["cohorts"]["patient"] = {
        "pack_id": "pack-002",
        "version_id": "ver-002",
        "receipt_sha256": "rcpt888",
        "samples": samples[12:],
    }
    good_lines = [IID_BMI_HEADER] + [f"{sid}\t{20 + i}" for i, sid in enumerate(samples)]
    done_multi, _ = _run_prepare(
        tmp_path, "\n".join(good_lines) + "\n", samples, manifest=multi_manifest
    )
    assert done_multi.returncode != 0
    assert "single cohort" in done_multi.stderr.lower()


# ---------------------------------------------------------------------------
# collect_results.py tests
# ---------------------------------------------------------------------------


def _write_sumstats(path: Path, rows: list[dict[str, str]]) -> None:
    fields = [CHROM_COL, "POS", "ID", "REF", "ALT", "A1", "OBS_CT", "BETA", "SE", "T_STAT", "P"]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _run_collect(
    tmp_path: Path,
    sumstats_rows: list[dict[str, str]],
    *,
    cohort_id: str = "gwas_bmi_01",
    extra_args: list[str] | None = None,
) -> tuple[SimpleNamespace, Path]:
    sumstats = tmp_path / f"{cohort_id}.PHENO1.glm.linear"
    _write_sumstats(sumstats, sumstats_rows)
    out_dir = tmp_path / "results"
    out_dir.mkdir(exist_ok=True)
    provenance_in = tmp_path / PROVENANCE_JSON
    provenance_in.write_text(
        json.dumps({"analysis_id": cohort_id, "manifest_sha256": "abc123"}),
        encoding="utf-8",
    )
    argv = [
        "--sumstats",
        str(sumstats),
        "--out-dir",
        str(out_dir),
        "--prefix",
        cohort_id,
        "--provenance-in",
        str(provenance_in),
        "--effective-pcs",
        "6",
    ]
    if extra_args:
        argv.extend(extra_args)
    done = _invoke_main(COLLECT_MOD, argv)
    return done, out_dir


def _sumstats_row(
    chrom: str,
    pos: str,
    p_value: str,
    *,
    beta: str = "0.1",
    se: str = "0.2",
    t_stat: str = "0.5",
) -> dict[str, str]:
    clean_chrom = chrom[3:] if chrom.startswith("chr") else chrom
    return {
        CHROM_COL: chrom,
        "POS": pos,
        "ID": f"{clean_chrom}:{pos}:A:G",
        "REF": "A",
        "ALT": "G",
        "A1": "G",
        "OBS_CT": "25",
        "BETA": beta,
        "SE": se,
        "T_STAT": t_stat,
        "P": p_value,
    }


def _synthetic_sumstats_rows(count: int = 250) -> list[dict[str, str]]:
    # Include p == 0.0 (underflow), genome-wide hit, NA, and normal rows.
    rows = [
        _sumstats_row("1", "100000", "0", beta="2.4", se="0.05", t_stat="48.0"),
        _sumstats_row("chr2", "200000", "1.2e-9", beta="1.2", se="0.18", t_stat="6.6"),
        _sumstats_row("22", "300000", "NA", beta="0.0", se="NA", t_stat="NA"),
    ]
    for idx in range(count):
        chrom = str((idx % 22) + 1)
        pos = str(500_000 + idx * 10_000)
        p_val = min(1.0, (idx + 1) / float(count + 2))
        rows.append(_sumstats_row(chrom, pos, f"{p_val:.6g}"))
    return rows


def test_collect_streams_top_100_preserves_zero_p_and_writes_summary_and_provenance(tmp_path):
    rows = _synthetic_sumstats_rows(250)
    done, out_dir = _run_collect(tmp_path, rows)

    assert done.returncode == 0, done.stderr
    with (out_dir / "gwas_bmi_01.top-hits.tsv").open(encoding="utf-8", newline="") as handle:
        top_hits = list(csv.DictReader(handle, delimiter="\t"))
    assert len(top_hits) == 100
    assert top_hits[0]["ID"] == "1:100000:A:G"
    assert float(top_hits[0]["P"]) == 0.0
    assert top_hits[1]["ID"] == "2:200000:A:G"
    # Verify monotonic non-decreasing p-values
    p_values = [float(r["P"]) for r in top_hits]
    assert p_values == sorted(p_values)

    summary = json.loads((out_dir / SUMMARY_JSON).read_text(encoding="utf-8"))
    assert summary["tested_variants"] == 252  # 250 + 2 valid special rows (NA excluded)
    assert summary["genome_wide_significant"] == 2
    assert summary["top_hit"]["ID"] == "1:100000:A:G"
    assert summary["effective_pcs"] == 6
    assert summary["lambda_gc"] is not None and math.isfinite(summary["lambda_gc"])

    provenance = json.loads((out_dir / "gwas_bmi_01.provenance.json").read_text(encoding="utf-8"))
    assert provenance["effective_pcs"] == 6
    assert provenance["tested_variants"] == 252


@pytest.mark.skipif(not HAS_MATPLOTLIB, reason="matplotlib not installed")
def test_collect_renders_manhattan_and_qq_pngs(tmp_path):
    done, out_dir = _run_collect(tmp_path, _synthetic_sumstats_rows(250))

    assert done.returncode == 0, done.stderr
    for suffix in ("manhattan.png", "qq.png"):
        png_path = out_dir / f"gwas_bmi_01.{suffix}"
        assert png_path.is_file()
        assert png_path.read_bytes().startswith(PNG_MAGIC)


def test_collect_bounded_memory_histogram_mode_produces_valid_plots_and_summary(tmp_path):
    rows = _synthetic_sumstats_rows(300)
    # Force the streaming histogram/binned path by setting max-exact-points below row count.
    done, out_dir = _run_collect(
        tmp_path,
        rows,
        extra_args=["--max-exact-points", "50"],
    )

    assert done.returncode == 0, done.stderr
    summary = json.loads((out_dir / SUMMARY_JSON).read_text(encoding="utf-8"))
    assert summary["tested_variants"] == 302
    assert summary["top_hit"]["ID"] == "1:100000:A:G"
    assert summary["lambda_gc"] is not None and math.isfinite(summary["lambda_gc"])
    if HAS_MATPLOTLIB:
        assert (out_dir / "gwas_bmi_01.manhattan.png").read_bytes().startswith(PNG_MAGIC)
        assert (out_dir / "gwas_bmi_01.qq.png").read_bytes().startswith(PNG_MAGIC)


def test_collect_handles_zero_valid_variants_cleanly(tmp_path):
    rows = [
        {
            CHROM_COL: "1",
            "POS": "100",
            "ID": "1:100:A:G",
            "REF": "A",
            "ALT": "G",
            "A1": "G",
            "OBS_CT": "25",
            "BETA": "NA",
            "SE": "NA",
            "T_STAT": "NA",
            "P": "NA",
        }
    ]
    done, out_dir = _run_collect(tmp_path, rows)

    assert done.returncode == 0, done.stderr
    summary = json.loads((out_dir / SUMMARY_JSON).read_text(encoding="utf-8"))
    assert summary["tested_variants"] == 0
    assert summary["top_hit"] is None
    with (out_dir / "gwas_bmi_01.top-hits.tsv").open(encoding="utf-8", newline="") as handle:
        assert list(csv.DictReader(handle, delimiter="\t")) == []


def test_collect_render_plots_writes_manhattan_and_qq_with_stub_backend(tmp_path, monkeypatch):
    saved_paths: list[str] = []
    stub_plt = ModuleType("matplotlib.pyplot")
    for fn_name in (
        "figure", "scatter", "axhline", "xticks", "xlabel", "ylabel",
        "title", "legend", "tight_layout", "plot", "xlim", "ylim", "close",
    ):
        setattr(stub_plt, fn_name, lambda *args, **kwargs: None)
    stub_plt.savefig = lambda path, **_kwargs: saved_paths.append(str(path))

    stub_mpl = ModuleType("matplotlib")
    stub_mpl.use = lambda _backend: None
    stub_mpl.pyplot = stub_plt
    monkeypatch.setitem(sys.modules, "matplotlib", stub_mpl)
    monkeypatch.setitem(sys.modules, "matplotlib.pyplot", stub_plt)

    exact_dir = tmp_path / "exact"
    binned_dir = tmp_path / "binned"
    exact_dir.mkdir()
    binned_dir.mkdir()
    done_exact, out_exact = _run_collect(exact_dir, _synthetic_sumstats_rows(80))
    assert done_exact.returncode == 0, done_exact.stderr
    done_binned, out_binned = _run_collect(
        binned_dir, _synthetic_sumstats_rows(120), extra_args=["--max-exact-points", "30"]
    )
    assert done_binned.returncode == 0, done_binned.stderr

    assert str(out_exact / "gwas_bmi_01.manhattan.png") in saved_paths
    assert str(out_exact / "gwas_bmi_01.qq.png") in saved_paths
    assert str(out_binned / "gwas_bmi_01.manhattan.png") in saved_paths
    assert str(out_binned / "gwas_bmi_01.qq.png") in saved_paths


# ---------------------------------------------------------------------------
# Pipeline descriptor & Nextflow configuration contract tests
# ---------------------------------------------------------------------------


def test_pipeline_yaml_matches_v2_cohort_contract_and_small_cohort_params():
    descriptor = yaml.safe_load((PIPELINE_DIR / "pipeline.yaml").read_text(encoding="utf-8"))
    data_input = descriptor["data_input"]
    assert data_input["contract"] == "dap-pack-manifest/v2"
    assert data_input["accepted_pack_kinds"] == ["cohort"]
    assert data_input["named_packs"] == ["cohort"]
    roles = {(a["role"], a["scope"], a["required"]) for a in data_input["required_assets"]}
    assert roles == {("pvcf", "release", True), ("pvcf_index", "release", True)}
    assert data_input["file_inputs"][0]["parameter"] == "phenotype_uri"
    assert data_input["file_inputs"][0]["extensions"] == [".phen", ".tsv", ".csv"]

    params_by_name = {p["name"]: p for p in descriptor["parameters"]}
    assert "genotype_format" not in params_by_name
    assert {"cohort_id", "phenotype_column", "sample_id_column", "n_pcs", "min_maf", "min_mac"} <= set(
        params_by_name
    )
    assert params_by_name["min_mac"]["default"] <= 10

    output_names = {o["name"] for o in descriptor["outputs"]}
    assert {"summary_statistics", "top_hits", "manhattan", "qq", "report", "provenance"} <= output_names
    assert not any("smiss" in o["path"] for o in descriptor["outputs"])


def test_nextflow_config_and_main_nf_hardening_invariants():
    config_text = (PIPELINE_DIR / "nextflow.config").read_text(encoding="utf-8")
    assert "nf-amazon@3.9.2" in config_text
    assert "params.plink2_image" in config_text
    assert "params.python_image" in config_text
    assert "params.plot_image" in config_text

    nf_text = (PIPELINE_DIR / "main.nf").read_text(encoding="utf-8")
    for required_token in (
        "READ_BUNDLES",
        "WRITE_RESULTS",
        "dap_input_manifest",
        "dap_output_uri",
        "--double-id",
        "--keep",
        "--allow-extra-chr",
        "--autosome",
        "--rm-dup",
        "--threads",
        "--memory",
        "--covar-variance-standardize",
        "--bad-ld",
        "--read-freq",
        "--glm hide-covar",
        "prepare_phenotype.py",
        "collect_results.py",
    ):
        assert required_token in nf_text, f"Missing {required_token} in main.nf"
    assert "qt-residualize" not in nf_text
    assert "genotype_format" not in nf_text
    assert "bgen_sample_uri" not in nf_text
    assert "metrics.smiss" not in nf_text
    assert "--missing sample-only" not in nf_text
    assert "cp qc/metrics.*" not in nf_text


def _deterministic_calls(variant_idx: int, sample_count: int) -> list[str]:
    """Deterministic Hardy-Weinberg-balanced genotype pattern without PRNGs."""
    gts = ("0/0", "0/1", "0/1", "1/1")
    return [
        gts[(variant_idx * 7 + s_idx * 5 + (variant_idx * s_idx) // 3) % len(gts)]
        for s_idx in range(sample_count)
    ]


def _write_synthetic_grch38_vcf(path: Path, samples: list[str], n_variants: int = 120) -> None:
    """Create a deterministic GRCh38 VCF with chrUn contigs, long indels, and _ sample IDs."""
    n_samples = len(samples)
    lines = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr1,length=248956422>",
        "##contig=<ID=chr2,length=242193529>",
        "##contig=<ID=chrUn_KI270442v1,length=392061>",
        "##contig=<ID=chrM,length=16569>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples),
    ]
    half = n_variants // 2
    for idx in range(half):
        pos = 100_000 + idx * 750_000
        calls = _deterministic_calls(idx, n_samples)
        lines.append(f"chr1\t{pos}\t.\tA\tG\t99\tPASS\t.\tGT\t" + "\t".join(calls))
    # Duplicate site + two >100bp indels on chr1 before chr2 (sorted like tabix pVCF).
    lines.append(
        "chr1\t100000\t.\tA\tG\t99\tPASS\t.\tGT\t"
        + "\t".join(_deterministic_calls(999, n_samples))
    )
    long_alt = "A" + ("CG" * 60)
    lines.append(
        "chr1\t99000000\t.\tA\t"
        + long_alt
        + "\t99\tPASS\t.\tGT\t"
        + "\t".join(_deterministic_calls(1001, n_samples))
    )
    lines.append(
        "chr1\t99500000\t.\tA\t"
        + long_alt
        + "T\t99\tPASS\t.\tGT\t"
        + "\t".join(_deterministic_calls(1002, n_samples))
    )
    for idx in range(half, n_variants):
        pos = 100_000 + (idx - half) * 750_000
        calls = _deterministic_calls(idx, n_samples)
        lines.append(f"chr2\t{pos}\t.\tA\tG\t99\tPASS\t.\tGT\t" + "\t".join(calls))
    lines.append(
        "chrUn_KI270442v1\t1000\t.\tC\tT\t99\tPASS\t.\tGT\t" + "\t".join("0/1" for _ in samples)
    )
    lines.append(
        "chrM\t500\t.\tG\tA\t99\tPASS\t.\tGT\t" + "\t".join("0/1" for _ in samples)
    )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


@pytest.mark.skipif(not HAS_PLINK2, reason="plink2 binary not installed locally")
def test_synthetic_25_sample_grch38_plink2_end_to_end(tmp_path):
    assert PLINK2_BIN is not None
    samples = _sample_ids(25, prefix="BGSI_")
    vcf_path = tmp_path / "synthetic_grch38.vcf"
    _write_synthetic_grch38_vcf(vcf_path, samples)

    pheno_lines = ["#IID   BMI"] + [
        f"{sid}   {20.0 + i * 0.7:.2f}" for i, sid in enumerate(samples)
    ]
    done, prepared = _run_prepare(
        tmp_path, "\n".join(pheno_lines) + "\n", samples, filename="cohort.phen"
    )
    assert done.returncode == 0, done.stderr

    qc_dir = tmp_path / "qc"
    qc_dir.mkdir()
    struct_dir = tmp_path / "structure"
    struct_dir.mkdir()
    assoc_dir = tmp_path / "association"
    assoc_dir.mkdir()

    def run_plink2(*args: str) -> None:
        proc = subprocess.run([PLINK2_BIN, *args], capture_output=True, text=True)
        assert proc.returncode == 0, f"plink2 failed: {proc.stderr}\n{proc.stdout}"

    run_plink2(
        "--vcf", str(vcf_path),
        "--double-id",
        "--keep", str(prepared / KEEP_TXT),
        "--allow-extra-chr",
        "--autosome",
        "--set-all-var-ids", "@:#:$r:$a",
        "--new-id-max-allele-len", "100", "truncate",
        "--threads", "2",
        "--memory", "1024",
        "--make-pgen",
        "--out", str(qc_dir / "raw"),
    )
    run_plink2(
        "--pfile", str(qc_dir / "raw"),
        "--rm-dup", "exclude-mismatch",
        "--pheno", str(prepared / PHENOTYPE_TSV), "--pheno-name", "PHENO1",
        "--geno", "0.02", "--mind", "0.02", "--maf", "0.01", "--mac", "5",
        "--hwe", "1e-6", "midp", "keep-fewhet",
        "--threads", "2", "--memory", "1024",
        "--make-pgen", "--out", str(qc_dir / "clean"),
    )
    run_plink2(
        "--pfile", str(qc_dir / "clean"),
        "--freq", "--hardy",
        "--threads", "2", "--memory", "1024",
        "--out", str(qc_dir / "metrics"),
    )
    run_plink2(
        "--pfile", str(qc_dir / "clean"),
        "--indep-pairwise", "500kb", "1", "0.2", "--bad-ld",
        "--threads", "2", "--memory", "1024",
        "--out", str(struct_dir / "prune"),
    )
    run_plink2(
        "--pfile", str(qc_dir / "clean"),
        "--extract", str(struct_dir / "prune.prune.in"),
        "--king-cutoff", "0.0884",
        "--threads", "2", "--memory", "1024",
        "--out", str(struct_dir / "king"),
    )
    run_plink2(
        "--pfile", str(qc_dir / "clean"),
        "--keep", str(struct_dir / "king.king.cutoff.in.id"),
        "--extract", str(struct_dir / "prune.prune.in"),
        "--read-freq", str(qc_dir / "metrics.afreq"),
        "--pca", "4",
        "--threads", "2", "--memory", "1024",
        "--out", str(struct_dir / "pca"),
    )
    run_plink2(
        "--pfile", str(qc_dir / "clean"),
        "--keep", str(struct_dir / "king.king.cutoff.in.id"),
        "--pheno", str(prepared / PHENOTYPE_TSV), "--pheno-name", "PHENO1",
        "--covar", str(struct_dir / "pca.eigenvec"), "--covar-name", "PC1,PC2,PC3,PC4",
        "--covar-variance-standardize",
        "--mac", "5",
        "--glm", "hide-covar",
        "--threads", "2", "--memory", "1024",
        "--out", str(assoc_dir / "gwas_bmi_01"),
    )

    glm_path = assoc_dir / "gwas_bmi_01.PHENO1.glm.linear"
    assert glm_path.is_file() and glm_path.stat().st_size > 0
    results_dir = tmp_path / "results"
    collect = _invoke_main(
        COLLECT_MOD,
        [
            "--sumstats", str(glm_path),
            "--out-dir", str(results_dir),
            "--prefix", "gwas_bmi_01",
            "--provenance-in", str(prepared / PROVENANCE_JSON),
            "--effective-pcs", "4",
        ],
    )
    assert collect.returncode == 0, collect.stderr
    summary = json.loads((results_dir / SUMMARY_JSON).read_text(encoding="utf-8"))
    assert summary["tested_variants"] >= 50
    assert summary["top_hit"] is not None

