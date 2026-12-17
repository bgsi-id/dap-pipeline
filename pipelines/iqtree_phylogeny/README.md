# IQ-TREE Phylogenetic Tree (`iqtree-phylogeny`)

`iqtree-phylogeny` builds a maximum-likelihood phylogenetic tree directly from
an uploaded multiple-sequence alignment in DAP project storage (plain or
gzipped multi-FASTA; PHYLIP is also accepted when invoked directly).

## Flow

1. **Validate alignment (`python:3.12-slim`):** Streams plain or `.gz` input
   without loading whole genomes into RAM, checks at least 4 unique taxon IDs,
   rejects blank/duplicate IDs or ragged FASTA lengths, and confirms any
   requested `outgroup` taxon exists.
2. **Extract SNP sites (`snp-sites`):** When `extract_snps` is enabled on a
   FASTA alignment (default `true`), extracts polymorphic sites (`snp-sites -m`)
   and computes invariant-site counts (`snp-sites -C`) for IQ-TREE `-fconst`
   ascertainment-bias correction. Users uploading SNP-only alignments can supply
   `invariant_sites` (`A,C,G,T`) explicitly.
3. **Infer tree (`iqtree` on on-demand nodes):** Runs IQ-TREE (`GTR+G` +
   `-B 1000` by default, or `--fast` without bootstrap for rapid screening of
   1,000+ isolates) on `cpu-amd64-ondemand` (`karpenter.sh/capacity-type=on-demand`)
   to avoid spot preemption, strictly capped at **32 GB RAM** and **16 vCPU**
   with a 20 h wall-time limit (inside the 24 h WES deadline) and automatic
   `.ckp.gz` checkpointing.
4. **Render plots & summary (`matplotlib`):** Parses the Newick tree with an
   iterative stack-based parser (safe for deeply nested 1,000+ isolate trees)
   and emits `SVG`, `PDF`, and `PNG` renders:
   - `<= 60` taxa: rectangular phylogram with tip labels and bootstrap values.
   - `61–300` taxa: circular phylogram with rotated tip labels.
   - `> 300` taxa: circular phylogram with tip labels hidden (open `.treefile`
     or `.nwk` in iTOL/FigTree for interactive zooming).

## Runtime contract

Launched by `dap-runtime` via `dap-project-files/v1` (no dataset pack or visa
required). All S3 staging and publishing uses `nf-amazon@3.9.2`. No reference
genome mount or object-store CLI is used.

## Outputs

- `results/<analysis_id>.treefile` — IQ-TREE Newick tree file.
- `results/<analysis_id>.nwk` — identical Newick copy with `.nwk` extension.
- `results/<analysis_id>.iqtree` — full IQ-TREE text report (model, likelihood,
  tree length, timing).
- `results/<analysis_id>.tree.svg` / `.pdf` / `.png` — adaptive tree plots.
- `results/<analysis_id>.snps.fasta` — extracted SNP alignment (when `extract_snps` ran).
- `results/run.json` — run provenance, alignment/SNP counts, likelihood, and layout metadata.
