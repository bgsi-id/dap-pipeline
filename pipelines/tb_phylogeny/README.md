# TB Phylogenetic Tree (`tb-phylogeny`)

`tb-phylogeny` constructs a maximum-likelihood *Mycobacterium tuberculosis*
phylogenetic tree directly from either a **project subfolder of per-sample
whole-genome VCFs** (e.g. `tbprofiler-profile` runs with
`call_whole_genome: true`) or a **governed dataset/cohort pack** containing
sample-level `vcf` assets.

## Flow

1. **Prepare H37Rv reference & single shared mask (`tb-profiler:7.0.1`):**
   Extracts the bundled H37Rv FASTA (`who_v3`, falling back to `tbdb`) and builds
   one sorted, merged, non-overlapping BED mask (`results/reference/shared_mask.bed`)
   combining:
   - TB-Profiler's official low-mappability / repetitive mask (`bedmask`).
   - All `PE` / `PPE` / `PE_PGRS` genes from the bundled H37Rv GFF3.
   - WHO v3 drug-resistance loci (`bed`) when `mask_dr_loci` is enabled (default `true`).
   - Any optional user-supplied `extra_mask_bed` intervals.

   The exact same mask is applied identically to both Illumina and ONT isolates.
2. **Per-sample low-coverage BED discovery or BAM fallback (`tb-profiler:7.0.1`):**
   Automatically matches companion `*.lowcov.bed.gz` / `*.lowcov.bed` depth
   masks emitted by `tbprofiler-profile` v0.5.0+ (or computes them via
   `samtools depth -aa` from companion `*.bam` files when present, capped with
   `maxForks = 16`). Variant-only VCFs without depth masks continue with an
   explicit `depth_mask: unavailable` warning recorded in `qc_summary.csv`.
3. **Parallel 4-layer N-masked consensus & fail-soft QC (`bcftools:1.21`, `maxForks = 16`):**
   Masks `shared_mask.bed` + per-sample low-coverage BED + ambiguous VCF calls
   (het, `QUAL < min_qual`, `FILTER != PASS/.`, `FMT/DP < min_depth`, indels) to `N`
   rather than reverting uncalled sites to H37Rv. Samples failing quality or
   exceeding `max_missing_pct` callable missingness (default `10%`) are
   quarantined to `results/qc_summary.csv` while the remaining cohort proceeds
   as long as `>= 4` passing isolates remain.
4. **Concatenate & extract SNPs (`snp-sites`):**
   Concatenates passing masked consensus sequences (plus optional masked `H37Rv`
   outgroup), extracts variable sites (`snp-sites -m`), and writes invariant-site
   counts (`snp-sites -C`) for IQ-TREE `-fconst A,C,G,T`.
5. **Infer tree (`iqtree` on on-demand nodes):**
   Runs IQ-TREE with `-st DNA` (`GTR+G` + `-B 1000` in `standard` mode, or `--fast`
   in `fast` screening mode) on `cpu-amd64-ondemand`, strictly capped at
   **32 GB RAM** and **16 vCPU**, 20 h wall time, with `.ckp.gz` checkpointing.
6. **SNP distances & transmission clusters (`snp-dists:1.2.0`):**
   Computes the pairwise SNP distance matrix (`results/<analysis_id>.snp_distances.tsv`)
   and single-linkage transmission clusters at `<= 5 SNP` and `<= 12 SNP`
   (`clusters_per_sample.csv` for preview; aggregate `cluster_summary.csv`
   without individual identifiers for Airlock reporting).
7. **Bundle iTOL annotations, annotated plots & self-contained HTML viewer:**
   Copies `*.itol.txt` or collates `*.results.json` strictly for QC-passing
   samples (matching `results/qc_summary.csv`), renders lineage- and
   DR-annotated `SVG` / `PDF` / `PNG` plots (`render_tree.py`), and generates a
   zero-CDN interactive `results/<analysis_id>.tree.html` viewer plus `results/run.json`.

## Outputs

- `results/qc_summary.csv`
- `results/<analysis_id>.treefile` / `.nwk` / `.iqtree`
- `results/<analysis_id>.tree.html` (interactive self-contained My Data viewer)
- `results/<analysis_id>.tree.svg` / `.pdf` / `.png`
- `results/<analysis_id>.snps.fasta`
- `results/<analysis_id>.snp_distances.tsv`
- `results/<analysis_id>.clusters_per_sample.csv` (My Data preview only)
- `results/<analysis_id>.cluster_summary.csv` (Airlock-safe aggregate)
- `results/reference/shared_mask.bed`
- `results/itol/*.itol.txt`
- `results/run.json`

## Runtime contract

Reuses existing pinned container images (no custom builds or reference mounts).
All staging and publishing uses `nf-amazon@3.9.2`.
