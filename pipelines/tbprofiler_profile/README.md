# TB-Profiler Profiling

`tbprofiler_profile` wraps [TB-Profiler](https://jodyphelan.gitbook.io/tb-profiler/)
as a DAP Nextflow pipeline for *Mycobacterium tuberculosis* drug-resistance and
lineage profiling across both **Illumina short-read** (e.g. RSUP Persahabatan)
and **Oxford Nanopore (ONT) / PacBio long-read** (e.g. RSPI Sulianti Saroso)
whole-genome sequencing workflows.

One workflow invocation accepts one sample or a batch of many; each sample is
profiled independently so the batch fans out horizontally without inter-sample
coupling, then fans back in to build a batch-level summary (plus cohort
collation on `latest`).

## Selectable Engine Versions

Users can choose `tbprofiler_version` per run:

- **`latest` (default — recommended for clinical use):**
  `quay.io/biocontainers/tb-profiler:7.0.1--pyhdfd78af_0`, bundling the
  **WHO v3 (2026)** resistance mutation catalogue (covering bedaquiline,
  delamanid, pretomanid, linezolid, clofazimine, BPaLM, and updated
  pre-XDR/XDR classifications), native `illumina` / `nanopore` / `pacbio`
  support (`bwa` for Illumina, `minimap2` for ONT/PacBio), local-`/tmp`
  scratch + dynamic `--ram` sizing, graceful `--no_delly` retry on sparse
  libraries, and automatic multi-sample **`tb-profiler collate`** cohort
  summaries.
- **`legacy` (retrospective reproducibility):**
  `quay.io/biocontainers/tb-profiler:3.0.8--pypyh5e36f6f_0` (`tbdb` Dec 2020
  catalogue), supporting `illumina` and `nanopore` without batch collation.

## Runtime contract

This public pipeline intentionally assumes it is launched by `dap-runtime`.
The pipeline does **not** configure a Kubernetes executor, namespace, service
account, IRSA role or cloud credentials. `dap-runtime` injects those settings
in its platform config and mounts the shared Nextflow work volume.

Unlike `variant_etl`, this pipeline needs no reference-genome or database
mount: both pinned TB-Profiler images ship the H37Rv reference and resistance/
lineage databases inside the container (`params.tbprofiler_image` and
`params.tbprofiler_legacy_image` in `nextflow.config`).

No process invokes an object-store CLI directly or embeds a bucket name;
Nextflow (`nf-amazon@3.9.2`) stages the governed FASTQ inputs and publishes
outputs.

## Flow

1. Validate `batch_id`, `tbprofiler_version` (`latest` | `legacy`), `platform`
   (`illumina` | `nanopore` | `pacbio`), `dap_output_uri`, and the resolved
   manifest (`urn:bgsi:dap:resolved-inputs:1`). Long-read platforms
   (`nanopore`, `pacbio`) reject unexpected `fastq_r2` assets upfront.
2. Map each sample to a sanitized `source_alias` (falling back to
   `display_name`, then `id`), disambiguated with a deterministic SHA-256
   suffix if two sanitized aliases collide.
3. Stage FASTQ files into isolated `input_r1/` and `input_r2/` directories
   (preventing basename collisions) and verify optional SHA-256 digests
   (supporting plain 64-hex or `sha256:` prefixed values).
4. Run `tb-profiler profile --platform <platform> --csv --txt` per sample (on
   `latest`, using container-local `--temp` scratch and `--ram` sized to the
   pod allocation, `--call_whole_genome` enabled by default for downstream
   phylogenetics, `--caller bcftools` automatically enabled for `nanopore`
   while `illumina`/`pacbio` keep default `freebayes`, and automatic single
   retry via `--no_delly` if `delly` cannot estimate library parameters on
   sparse/targeted libraries), index `bam/*.bam`,
   and compute per-sample low-coverage intervals (`depth < min_depth`, default
   `10x`) via `samtools depth -aa` into `coverage/<sample>.lowcov.bed.gz` and
   `coverage/<sample>.coverage_stats.json`.
5. On `latest`, run `tb-profiler collate` across all samples to publish
   cohort-wide TSV/CSV resistance & lineage tables (`results/tbprofiler.txt`,
   `results/tbprofiler.csv`, and variant matrices), plus `--itol` annotation
   files under `results/itol/` when `generate_itol` is enabled (default `true`).
6. Build `results/qc_summary.csv` and `results/run.json` recording `batch_id`,
   `tbprofiler_version_profile`, `platform`, exact `tbprofiler_version` and
   `db_version`, `samples`, `sample_map`, and per-sample `sample_summaries`
   (including `genome_breadth_10x_pct` and `genome_mean_depth`).

## Inputs

This pipeline supports three mutually exclusive input modes:

1. **Governed dataset / cohort pack (`dap_input_manifest`):**
   `urn:bgsi:dap:resolved-inputs:1` containing one or more governed samples.
   Each sample requires a `fastq_r1` asset; `fastq_r2` is optional and used
   for paired-end Illumina sequencing.
2. **Batch FASTQ folder (`fastq_dir_uri`):**
   Processes all `*.fastq.gz` / `*.fq.gz` / `*.fastq` / `*.fq` isolates inside a
   folder, automatically pairing Illumina `_R1`/`_R2` (`_1`/`_2`) mates or
   handling single-end ONT Nanopore / PacBio reads.
3. **Uploaded single-sample project FASTQ files (`reads_r1_uri` + optional `reads_r2_uri`):**
   Hospital hubs (e.g. RSPI Sulianti Saroso for single-end ONT Nanopore or
   RSUP Persahabatan for paired-end Illumina) can launch TB-Profiler directly
   on FASTQ files uploaded into their DAP project storage without requiring a
   BGSi dataset pack or visa. Set `sample_name` optionally; otherwise the
   sample label is derived automatically from the `reads_r1_uri` filename stem.

Example user-visible parameters are in `params.example.json`.

## Outputs

- `results/<sample_label>/bam/*.bam` — alignment against H37Rv.
- `results/<sample_label>/bam/*.bam.bai` — BAM index.
- `results/<sample_label>/coverage/*.lowcov.bed.gz` — 0-based BED intervals with coverage below `min_depth` (`10x` default) for reference-bias-free consensus building in `tb-phylogeny`.
- `results/<sample_label>/coverage/*.coverage_stats.json` — whole-genome breadth and mean depth metrics.
- `results/<sample_label>/vcf/*.vcf.gz` — variant calls against H37Rv.
- `results/<sample_label>/results/*.json` — per-sample resistance/lineage JSON.
- `results/<sample_label>/results/*.csv` — per-sample tabular CSV report.
- `results/<sample_label>/results/*.txt` — per-sample human-readable text report.
- `results/tbprofiler.csv` — cohort collated resistance & lineage CSV (`latest`).
- `results/tbprofiler.txt` — cohort collated resistance & lineage TSV (`latest`).
- `results/tbprofiler.variants.csv` — cohort collated variant matrix CSV (`latest`).
- `results/tbprofiler.variants.txt` — cohort collated variant matrix TSV (`latest`).
- `results/itol/*.itol.txt` — lineage and drug-resistance iTOL annotation files (`latest`, when `generate_itol` is enabled).
- `results/run.json` — batch-level provenance & summary (`pipeline`,
  `batch_id`, `tbprofiler_version_profile`, `platform`, `tbprofiler_version`,
  `db_version`, `collated`, `collated_files`, `samples`, `sample_map`, and
  `sample_summaries`).
