# TB-Profiler Profiling

`tbprofiler_profile` wraps [TB-Profiler](https://jodyphelan.gitbook.io/tb-profiler/)
as a DAP Nextflow pipeline. Given whole-genome sequencing reads for a
*Mycobacterium tuberculosis* isolate, TB-Profiler aligns them to the H37Rv
reference, calls variants, and matches those variants against curated
resistance-mutation and lineage-marker databases bundled inside the tool. The
output per sample includes a resistance/lineage report (JSON, CSV, and TXT),
the indexed alignment (BAM + BAI), and the variant calls (VCF) it was derived
from.

One workflow invocation accepts one sample or a batch of many; each sample is
profiled independently so the batch fans out and back in without any
inter-sample coupling.

## Runtime contract

This public pipeline intentionally assumes it is launched by `dap-runtime`.
The pipeline does **not** configure a Kubernetes executor, namespace, service
account, IRSA role or cloud credentials. `dap-runtime` injects those settings
in its platform config and mounts the shared Nextflow work volume.

Unlike `variant_etl`, this pipeline needs no reference-genome or database
mount: TB-Profiler ships its H37Rv reference and resistance/lineage databases
inside its own container image, so there is no `/reference` dependency to
manage. `params.tbprofiler_image` is a public, version-pinned biocontainer
(`nextflow.config`), not a private per-deployment image.

No process invokes an object-store CLI directly or embeds a bucket name;
Nextflow (`nf-amazon@3.9.2`) stages the governed FASTQ inputs and publishes
outputs.

## Flow

1. Resolve the manifest into one record per sample: a required `fastq_r1`
   asset and an optional `fastq_r2` asset. Presence of `fastq_r2` decides
   paired- vs single-end mode. Sample output folders use a sanitized
   `source_alias` (falling back to `display_name`, then `id`), disambiguated
   with a deterministic hash suffix if two sanitized aliases collide.
2. Stage each sample's FASTQ file(s) into isolated `input_r1/` and `input_r2/`
   directories (avoiding basename collisions) and verify their SHA-256 against
   the manifest when supplied (accepting plain 64-hex or `sha256:` prefixed
   digests).
3. Run `tb-profiler profile --csv --txt` per sample: align to H37Rv, call
   variants, generate JSON/CSV/TXT reports, and ensure a `.bam.bai` index
   exists alongside every BAM file.
4. Publish each sample's BAM, BAI, VCF, JSON, CSV, and TXT outputs under
   `results/<sample_label>/`, plus a batch-level `results/run.json` summary
   listing the pipeline id, `batch_id`, processed sample labels, and
   `sample_map` (`sample_label -> sample_id`).

## Inputs

The normal `dap-runtime` input is `urn:bgsi:dap:resolved-inputs:1`: one or
more governed samples. Each sample requires a `fastq_r1` asset; a `fastq_r2`
asset is optional and selects paired-end mode when present. No catalog
checksum is required for launch — Nextflow stages the assets and, when the
manifest carries a SHA-256, this pipeline validates and verifies the staged copy
against it before profiling.

Example user-visible parameters are in `params.example.json`; `dap-runtime`
supplies the resolved `dap_input_manifest` and generated `dap_output_uri`.

## Outputs

- `results/<sample_label>/bam/*.bam` — alignment against H37Rv.
- `results/<sample_label>/bam/*.bam.bai` — BAM index for genome browsers and
  downstream tools.
- `results/<sample_label>/vcf/*.vcf.gz` — variant calls against H37Rv.
- `results/<sample_label>/results/*.json` — resistance/lineage call.
- `results/<sample_label>/results/*.csv` — tabular CSV drug-resistance and
  lineage summary.
- `results/<sample_label>/results/*.txt` — human-readable text report.
- `results/run.json` — batch-level summary (`pipeline`, `batch_id`, `samples`,
  and `sample_map`).
