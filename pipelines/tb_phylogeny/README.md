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
2. **Parallel per-sample consensus (`bcftools:1.21`):**
   Runs one lightweight task per isolate (avoiding `bcftools merge` across
   1,000+ VCFs). Rejects multi-sample VCFs and skips `.delly.`, `.targets.`,
   `.csq.`, and `.sv.` files automatically. Keeps homozygous/haploid biallelic
   `PASS`/`.` SNPs (`QUAL >= min_qual` or `.`, `GT="alt" && GT!="het"`),
   normalizes H37Rv contig aliases (`NC_000962.3`, `AL123456.3`, `H37Rv`,
   `MT_H37Rv`), and runs `bcftools consensus -H A -m shared_mask.bed -M N`.
3. **Concatenate & extract SNPs (`snp-sites`):**
   Concatenates masked consensus sequences (plus optional masked `H37Rv`
   outgroup), extracts variable sites (`snp-sites -m`), and writes invariant-site
   counts (`snp-sites -C`) for IQ-TREE `-fconst A,C,G,T`.
4. **Infer tree (`iqtree` on on-demand nodes):**
   Runs IQ-TREE with `-st DNA` (`GTR+G` + `-B 1000` default, or `--fast` without
   bootstrap) on `cpu-amd64-ondemand`, strictly capped at **32 GB RAM** and
   **16 vCPU**, 20 h wall time, with `.ckp.gz` checkpointing.
5. **Bundle optional iTOL annotations:**
   Copies any `*.itol.txt` found inside `vcf_dir_uri`, or runs
   `tb-profiler collate --itol` on companion `*.results.json` files when no
   `*.itol.txt` already exist.
6. **Render plots & summary (`matplotlib`):**
   Reuses `pipelines/iqtree_phylogeny/bin/render_tree.py` (iterative stack-based
   Newick parser; rectangular `<= 60` taxa, circular `61–300` labeled, circular
   `> 300` unlabeled) to emit `SVG`, `PDF`, and `PNG` plus `results/run.json`.

## Outputs

- `results/<analysis_id>.treefile` / `.nwk` / `.iqtree`
- `results/<analysis_id>.tree.svg` / `.pdf` / `.png`
- `results/<analysis_id>.snps.fasta`
- `results/reference/shared_mask.bed`
- `results/itol/*.itol.txt` (when companion iTOL or TB-Profiler JSON files exist)
- `results/run.json`

## Runtime contract

Reuses existing pinned container images (no new images or reference mounts).
All staging and publishing uses `nf-amazon@3.9.2`.
