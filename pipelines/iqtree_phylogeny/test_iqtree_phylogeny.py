"""Contract, validation, layout/render, and summary tests for pipelines/iqtree_phylogeny."""

from __future__ import annotations

import base64
import gzip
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
MAIN_NF = PIPELINE_DIR / "main.nf"
NEXTFLOW_CONFIG = PIPELINE_DIR / "nextflow.config"
PIPELINE_YAML = PIPELINE_DIR / "pipeline.yaml"
PARAMS_EXAMPLE = PIPELINE_DIR / "params.example.json"
README_MD = PIPELINE_DIR / "README.md"
VALIDATE_SCRIPT = PIPELINE_DIR / "bin" / "validate_alignment.py"
RENDER_SCRIPT = PIPELINE_DIR / "bin" / "render_tree.py"
SUMMARY_SCRIPT = PIPELINE_DIR / "bin" / "build_run_summary.py"

HAS_MATPLOTLIB = importlib.util.find_spec("matplotlib") is not None


def _load_module(script_path: Path, module_name: str):
    spec = importlib.util.spec_from_file_location(module_name, script_path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _make_stub_matplotlib(monkeypatch, saved_files: list[tuple[str, str]]):
    class _StubLineCollection:
        def __init__(self, segments, **kwargs):
            self.segments = segments
            self.kwargs = kwargs

    class _StubAxes:
        def __init__(self):
            self.collections = []
            self.texts = []
            self.plots = []
            self.title = ""

        def add_collection(self, coll):
            self.collections.append(coll)

        def text(self, *args, **kwargs):
            self.texts.append((args, kwargs))

        def plot(self, *args, **kwargs):
            self.plots.append((args, kwargs))

        def set_xlim(self, *_args, **_kwargs):
            pass

        def set_ylim(self, *_args, **_kwargs):
            pass

        def set_aspect(self, *_args, **_kwargs):
            pass

        def axis(self, *_args, **_kwargs):
            pass

        def set_title(self, title, **_kwargs):
            self.title = title

    class _StubFigure:
        def __init__(self):
            self.axes = _StubAxes()

        def tight_layout(self):
            pass

        def savefig(self, target, format="png", **_kwargs):
            Path(target).write_bytes(f"STUB-{format}".encode("ascii"))
            saved_files.append((str(target), format))

    stub_mpl = ModuleType("matplotlib")
    stub_mpl.use = lambda _backend: None
    stub_plt = ModuleType("matplotlib.pyplot")
    created_figs: list[_StubFigure] = []

    def _subplots(**_kwargs):
        fig = _StubFigure()
        created_figs.append(fig)
        return fig, fig.axes

    stub_plt.subplots = _subplots
    stub_plt.close = lambda _fig: None
    stub_coll = ModuleType("matplotlib.collections")
    stub_coll.LineCollection = _StubLineCollection
    stub_mpl.pyplot = stub_plt
    stub_mpl.collections = stub_coll

    monkeypatch.setitem(sys.modules, "matplotlib", stub_mpl)
    monkeypatch.setitem(sys.modules, "matplotlib.pyplot", stub_plt)
    monkeypatch.setitem(sys.modules, "matplotlib.collections", stub_coll)
    return created_figs


def _pectinate_newick(n_taxa: int) -> str:
    """Build a deeply nested caterpillar tree of depth n_taxa - 1."""
    tree = "T0:0.001"
    for idx in range(1, n_taxa):
        tree = f"({tree},T{idx}:0.001):0.001"
    return tree + ";"


def _balanced_newick(names: list[str], branch: float = 0.01) -> str:
    nodes = [f"{name}:{branch}" for name in names]
    while len(nodes) > 1:
        nxt = []
        for idx in range(0, len(nodes), 2):
            if idx + 1 < len(nodes):
                nxt.append(f"({nodes[idx]},{nodes[idx + 1]})95:{branch}")
            else:
                nxt.append(nodes[idx])
        nodes = nxt
    return nodes[0] + ";"


def test_pipeline_descriptor_contract_and_catalog():
    descriptor = yaml.safe_load(PIPELINE_YAML.read_text(encoding="utf-8"))
    assert descriptor["id"] == "iqtree-phylogeny"
    assert descriptor["version"] == "0.1.1"
    assert descriptor["engine"] == "nextflow"
    assert descriptor["entrypoint"] == "main.nf"
    assert descriptor["data_input"]["allow_project_files_only"] is True

    file_inputs = {item["id"]: item for item in descriptor["data_input"]["file_inputs"]}
    aln = file_inputs["alignment_file"]
    assert aln["parameter"] == "alignment_uri"
    assert aln["required"] is True
    assert set(aln["extensions"]) == {".fasta", ".fa", ".fna", ".fasta.gz", ".fa.gz", ".fna.gz"}

    params = {item["name"]: item for item in descriptor["parameters"]}
    assert params["analysis_id"]["required"] is True
    assert params["model"]["default"] == "GTR+G"
    assert params["model"]["options"] == ["GTR+G", "GTR+F+G4", "HKY+G", "JC+G", "MFP"]
    assert params["bootstrap_replicates"]["default"] == 1000
    assert params["fast_mode"]["default"] is False
    assert params["extract_snps"]["default"] is True
    assert params["invariant_sites"]["required"] is False
    assert params["outgroup"]["required"] is False

    outputs = {item["name"]: item["path"] for item in descriptor["outputs"]}
    assert outputs == {
        "treefile": "results/*.treefile",
        "newick": "results/*.nwk",
        "iqtree_report": "results/*.iqtree",
        "tree_svg": "results/*.tree.svg",
        "tree_pdf": "results/*.tree.pdf",
        "tree_png": "results/*.tree.png",
        "snp_alignment": "results/*.snps.fasta",
        "run": "results/run.json",
    }

    example = json.loads(PARAMS_EXAMPLE.read_text(encoding="utf-8"))
    assert example["model"] == "GTR+G"
    assert example["bootstrap_replicates"] == 1000

    validate_mod = _load_module(
        REPO_ROOT / ".github" / "scripts" / "validate_catalog.py",
        "validate_catalog_iqtree_test",
    )
    errors, _infos = validate_mod.validate(REPO_ROOT)
    assert errors == []

    images_mod = _load_module(
        REPO_ROOT / ".github" / "scripts" / "list_images.py",
        "list_images_iqtree_test",
    )
    images, _skipped, img_errors = images_mod.discover(REPO_ROOT)
    assert img_errors == []
    refs = sorted(
        item["image_ref"]
        for item in images
        if "pipelines/iqtree_phylogeny/nextflow.config" in item["sources"]
    )
    assert refs == [
        "python:3.12-slim",
        "quay.io/biocontainers/iqtree:2.4.0--h503566f_0",
        "quay.io/biocontainers/matplotlib:3.1.2--2",
        "quay.io/biocontainers/snp-sites:2.5.1--h577a1d6_7",
    ]


def test_nextflow_config_and_main_nf_enforce_ondemand_32gb_cap_and_safety():
    config_text = NEXTFLOW_CONFIG.read_text(encoding="utf-8")
    assert re.search(r"plugins\s*\{\s*id\s+'nf-amazon@3\.9\.2'\s*\}", config_text)
    assert "version = '0.1.1'" in config_text
    assert "karpenter.sh/capacity-type=on-demand,dap.bgsi.go.id/runtime-pool=cpu-amd64-ondemand" in config_text
    assert "params.iqtree_memory_gb = 32" in config_text
    assert "params.iqtree_max_cpus = 16" in config_text

    nf_text = MAIN_NF.read_text(encoding="utf-8")
    assert "pod nodeSelector: params.on_demand_node_selector" in nf_text
    assert "def MAX_IQTREE_MEMORY_GB = 32" in nf_text
    assert "def MAX_IQTREE_CPUS = 16" in nf_text
    assert "bounded_iqtree_memory_gb(params.iqtree_memory_gb, task.attempt, 32)" in nf_text
    assert "bounded_iqtree_cpus(params.iqtree_max_cpus, 16)" in nf_text
    assert "errorStrategy 'retry'" in nf_text
    assert "snp-sites -m -o" in nf_text
    assert "snp-sites -C" in nf_text
    assert "-fconst" in nf_text
    assert "--fast" in nf_text
    assert "cp '${analysis_id}.treefile' '${analysis_id}.nwk'" in nf_text
    assert "path \"${analysis_id}.ckp.gz\", optional: true, emit: checkpoint" in nf_text
    assert "path alignment_file, stageAs: 'input_alignment/*'" in nf_text
    assert "MPLCONFIGDIR" in nf_text
    assert "text.contains('..')" in nf_text
    assert nf_text.count("\n    stub:\n") == 4


def test_validate_alignment_accepts_gzipped_fasta_and_phylip(tmp_path):
    mod = _load_module(VALIDATE_SCRIPT, "validate_alignment_test")
    fa_gz = tmp_path / "cohort.fasta.gz"
    with gzip.open(fa_gz, "wt", encoding="utf-8") as handle:
        handle.write(
            ">S1 isolate one\nACGT\nACGA\n"
            ">S2\nACGTACGT\n"
            ">S3\nTCGTACGA\n"
            ">H37Rv reference\nTCGTACGT\n"
        )
    out_aln = tmp_path / "validated.aln"
    out_stats = tmp_path / "stats.json"
    out_fmt = tmp_path / "fmt.txt"
    rc = mod.main([
        "--input", str(fa_gz),
        "--out-alignment", str(out_aln),
        "--out-stats", str(out_stats),
        "--out-format", str(out_fmt),
        "--outgroup", "H37Rv",
    ])
    assert rc == 0
    assert out_fmt.read_text(encoding="utf-8").strip() == "fasta"
    stats = json.loads(out_stats.read_text(encoding="utf-8"))
    assert stats["n_taxa"] == 4
    assert stats["alignment_length"] == 8
    assert stats["is_gzipped"] is True
    assert stats["outgroup"] == "H37Rv"

    phy = tmp_path / "cohort.phy"
    phy.write_text("4 4\nA ACGT\nB ACGA\nC TCGT\nD TCGA\n", encoding="utf-8")
    stats_phy = mod.validate_alignment(
        phy, tmp_path / "p.aln", tmp_path / "p.json", tmp_path / "p.fmt"
    )
    assert stats_phy["format"] == "phy"
    assert stats_phy["n_taxa"] == 4


@pytest.mark.parametrize(
    "content,outgroup,expected_error",
    [
        ("", None, "empty"),
        (">S1\nACGT\n>S2\nACGA\n>S3\nTCGT\n", None, "at least 4"),
        (">S1\nACGT\n>S1\nACGA\n>S3\nTCGT\n>S4\nTCGA\n", None, "duplicate taxon ID"),
        (">   \nACGT\n>S2\nACGA\n>S3\nTCGT\n>S4\nTCGA\n", None, "empty taxon ID"),
        (">S1\nACGT\n>S2\nACG\n>S3\nTCGT\n>S4\nTCGA\n", None, "does not match expected"),
        (">S1\nACGT\n>S2\nACGA\n>S3\nTCGT\n>S4\nTCGA\n", "MISSING", "not found"),
        (">S(1)\nACGT\n>S2\nACGA\n>S3\nTCGT\n>S4\nTCGA\n", None, "unsupported Newick"),
        ("not a fasta or phylip\n", None, "Unrecognized alignment"),
    ],
)
def test_validate_alignment_rejects_invalid_inputs(tmp_path, content, outgroup, expected_error):
    mod = _load_module(VALIDATE_SCRIPT, "validate_alignment_err_test")
    src = tmp_path / "bad.fasta"
    src.write_text(content, encoding="utf-8")
    with pytest.raises(ValueError, match=expected_error):
        mod.validate_alignment(
            src, tmp_path / "out.aln", tmp_path / "stats.json", tmp_path / "fmt.txt", outgroup=outgroup
        )


def test_render_tree_adaptive_layouts_and_deep_pectinate_tree(tmp_path, monkeypatch):
    mod = _load_module(RENDER_SCRIPT, "render_tree_test")

    # 5-taxon -> rectangular with tip labels and support values
    saved: list[tuple[str, str]] = []
    figs = _make_stub_matplotlib(monkeypatch, saved)
    small_nwk = tmp_path / "small.treefile"
    small_nwk.write_text("((A:0.01,B:0.02)99:0.03,(C:0.01,(D:0.005,E:0.005)88:0.01)92:0.02);", encoding="utf-8")
    small_meta = tmp_path / "small.meta.json"
    assert mod.main([
        "--treefile", str(small_nwk),
        "--out-prefix", str(tmp_path / "small.tree"),
        "--title", "Small cohort",
        "--out-meta", str(small_meta),
    ]) == 0
    small_info = json.loads(small_meta.read_text(encoding="utf-8"))
    assert small_info["n_taxa"] == 5
    assert small_info["layout"] == "rectangular"
    assert small_info["show_tip_labels"] is True
    assert {fmt for _, fmt in saved} == {"svg", "pdf", "png"}
    assert len(figs[0].axes.collections) == 1

    # 80-taxon -> circular with tip labels
    med_nwk = tmp_path / "med.treefile"
    med_nwk.write_text(_balanced_newick([f"ISO_{i:03d}" for i in range(80)]), encoding="utf-8")
    med_info = mod.render_tree_files(med_nwk, tmp_path / "med.tree", "Medium")
    assert med_info["n_taxa"] == 80
    assert med_info["layout"] == "circular"
    assert med_info["show_tip_labels"] is True

    # 1,500-taxon deeply nested pectinate tree -> iterative parser avoids RecursionError, labels hidden
    deep_root = mod.parse_newick(_pectinate_newick(1500))
    deep_layout = mod.compute_layout(deep_root)
    assert deep_layout["n_taxa"] == 1500
    assert deep_layout["layout"] == "circular"
    assert deep_layout["show_tip_labels"] is False


@pytest.mark.skipif(not HAS_MATPLOTLIB, reason="matplotlib not installed")
def test_render_tree_real_matplotlib_outputs(tmp_path):
    mod = _load_module(RENDER_SCRIPT, "render_tree_real_test")
    nwk = tmp_path / "real.treefile"
    nwk.write_text("((A:0.01,B:0.02)99:0.03,(C:0.01,D:0.02)95:0.03);", encoding="utf-8")
    mod.render_tree_files(nwk, tmp_path / "real.tree", "Real")
    for ext in ("svg", "pdf", "png"):
        assert (tmp_path / f"real.tree.{ext}").stat().st_size > 0


def test_build_run_summary_parses_iqtree_report_and_metadata(tmp_path):
    mod = _load_module(SUMMARY_SCRIPT, "iqtree_summary_test")
    report = tmp_path / "mtb.iqtree"
    report.write_text(
        "IQ-TREE multicore version 2.4.0 for Linux x86 64-bit\n"
        "Model of substitution: GTR+F+G4\n"
        "Log-likelihood of the tree: -123456.789 (s.e. 12.3)\n"
        "Total tree length (sum of branch lengths): 0.0456\n",
        encoding="utf-8",
    )
    aln_stats = tmp_path / "aln.json"
    aln_stats.write_text(json.dumps({
        "source_name": "mtb.fasta.gz",
        "format": "fasta",
        "n_taxa": 120,
        "alignment_length": 4411532,
        "outgroup": "H37Rv",
        "taxa_sha256": "abc123",
    }), encoding="utf-8")
    prep_stats = tmp_path / "prep.json"
    prep_stats.write_text(json.dumps({
        "fconst": "750000,1450000,1450000,750000",
        "snp_sites": 11532,
        "snps_extracted": True,
    }), encoding="utf-8")
    plot_stats = tmp_path / "plot.json"
    plot_stats.write_text(json.dumps({
        "layout": "circular",
        "show_tip_labels": True,
        "has_branch_lengths": True,
        "max_depth": 0.008,
    }), encoding="utf-8")
    meta_b64 = base64.b64encode(json.dumps({
        "version": "0.1.0",
        "analysis_id": "mtb-rspi-rsp",
        "model": "GTR+G",
        "bootstrap_replicates": 1000,
        "fast_mode": False,
        "extract_snps": True,
    }).encode("utf-8")).decode("ascii")
    out_file = tmp_path / "results" / "run.json"

    assert mod.main([
        "--meta-b64", meta_b64,
        "--alignment-stats", str(aln_stats),
        "--prep-stats", str(prep_stats),
        "--plot-stats", str(plot_stats),
        "--iqtree-report", str(report),
        "--output", str(out_file),
    ]) == 0
    summary = json.loads(out_file.read_text(encoding="utf-8"))
    assert summary["pipeline"] == "iqtree-phylogeny"
    assert summary["n_taxa"] == 120
    assert summary["snp_sites"] == 11532
    assert summary["fconst"] == "750000,1450000,1450000,750000"
    assert summary["iqtree_version"] == "2.4.0"
    assert summary["selected_model"] == "GTR+F+G4"
    assert summary["log_likelihood"] == pytest.approx(-123456.789)
    assert summary["plot"]["layout"] == "circular"
    assert summary["outputs"]["snp_alignment"] == "results/mtb-rspi-rsp.snps.fasta"

    # IQ-TREE 2.4.0 built-date header without "multicore version"
    report.write_text(
        "IQ-TREE 2.4.0 built Feb 12 2025\n"
        "Model of substitution: GTR+F+G4\n"
        "Log-likelihood of the tree: -5149051.3452 (s.e. 679.2)\n"
        "Total tree length (sum of branch lengths): 0.0003\n",
        encoding="utf-8",
    )
    parsed_240 = mod.parse_iqtree_report(report)
    assert parsed_240["iqtree_version"] == "2.4.0"


def test_readme_documents_ondemand_and_outputs():
    readme = README_MD.read_text(encoding="utf-8")
    assert "cpu-amd64-ondemand" in readme
    assert "32 GB" in readme
    assert ".treefile" in readme
    assert ".nwk" in readme
    assert "nf-amazon@3.9.2" in readme
