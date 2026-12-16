nextflow.enable.dsl = 2

include { READ_BUNDLES; WRITE_RESULTS } from '../base_nf/modules/bundle'

/*
 * Governed quantitative-trait GWAS:
 * resolved cohort pack (dap-pack-manifest/v2) + project phenotype table ->
 * autosomal PLINK2 QC -> KING relatedness & adaptive PCA -> linear --glm ->
 * bounded-memory top hits, summary JSON, and Manhattan/QQ plots.
 */
params.dap_input_manifest = null
params.dap_output_uri = null
params.phenotype_uri = null
params.cohort_id = null
params.sample_id_column = 'IID'
params.phenotype_column = null
params.output_dir = 'results'
params.n_pcs = 10
params.min_maf = 0.01
params.min_mac = 5
params.min_geno = 0.02
params.min_mind = 0.02
params.min_hwe = '1e-6'
params.king_cutoff = 0.0884
params.cpus = 8
params.plink_memory = '32 GB'

process PREPARE_PHENOTYPE {
    tag "${params.cohort_id}"
    cpus 1
    memory '2 GB'
    container params.python_image

    input:
    path manifest
    path phenotypes

    output:
    path 'prepared'

    script:
    """
    set -euo pipefail
    python3 '${projectDir}/bin/prepare_phenotype.py' \
      --phenotypes '${phenotypes}' \
      --manifest '${manifest}' \
      --sample-id-column '${params.sample_id_column}' \
      --phenotype-column '${params.phenotype_column}' \
      --cohort-id '${params.cohort_id}' \
      --out-dir prepared
    """

    stub:
    """
    mkdir -p prepared
    printf '#FID\tIID\tPHENO1\nS1\tS1\t1.0\n' > prepared/phenotype.tsv
    printf '#FID\tIID\nS1\tS1\n' > prepared/keep.txt
    printf 'cohort_samples\t20\nsamples_with_phenotype\t20\n' > prepared/phenotype-metrics.tsv
    printf '{"analysis_id":"%s"}\n' '${params.cohort_id}' > prepared/provenance.json
    """
}

process IMPORT_AND_QC {
    tag "${params.cohort_id}"
    cpus params.cpus
    memory params.plink_memory
    container params.plink2_image

    input:
    path prepared
    tuple path(pvcf), path(pvcf_index)

    output:
    path 'qc', emit: qc
    path 'prepared', emit: prepared

    script:
    def plinkMemMb = Math.max(1024, (int) (task.memory.toMega() * 0.85))
    """
    set -euo pipefail
    mkdir -p qc
    plink2 --vcf '${pvcf}' \
      --double-id \
      --keep prepared/keep.txt \
      --allow-extra-chr \
      --autosome \
      --set-all-var-ids '@:#:\$r:\$a' \
      --new-id-max-allele-len 100 truncate \
      --threads ${task.cpus} \
      --memory ${plinkMemMb} \
      --make-pgen \
      --out qc/raw

    awk 'NR == 1 { for (i = 1; i <= NF; i++) if (\$i == "IID" || \$i == "#IID") col = i; if (!col) exit 1; next } NF > 0 { print \$col }' qc/raw.psam | sort > qc/imported-samples.txt
    awk '!/^#/ && NF > 0 { print \$2 }' prepared/keep.txt | sort > qc/requested-samples.txt
    if ! diff -u qc/requested-samples.txt qc/imported-samples.txt; then
      echo 'Resolved phenotyped cohort samples are not fully present in the release pVCF' >&2
      exit 1
    fi

    plink2 --pfile qc/raw \
      --rm-dup exclude-mismatch \
      --pheno prepared/phenotype.tsv --pheno-name PHENO1 \
      --geno ${params.min_geno} \
      --mind ${params.min_mind} \
      --maf ${params.min_maf} \
      --mac ${params.min_mac} \
      --hwe ${params.min_hwe} midp keep-fewhet \
      --threads ${task.cpus} \
      --memory ${plinkMemMb} \
      --make-pgen \
      --out qc/clean

    n_samples=\$(awk '!/^#/ && NF > 0 { c++ } END { print c + 0 }' qc/clean.psam)
    n_variants=\$(awk '!/^#/ && NF > 0 { c++ } END { print c + 0 }' qc/clean.pvar)
    if [ "\${n_samples}" -lt 20 ]; then
      echo "Too few samples (\${n_samples}) remained after QC (--mind ${params.min_mind}); at least 20 are required" >&2
      exit 1
    fi
    if [ "\${n_variants}" -lt 1 ]; then
      echo "No variants remained after QC (--maf ${params.min_maf}, --mac ${params.min_mac}, --geno ${params.min_geno}); lower min_mac or min_maf for small cohorts" >&2
      exit 1
    fi

    # Variant-level aggregate QC metrics only (never publish per-sample smiss).
    plink2 --pfile qc/clean \
      --freq \
      --hardy \
      --threads ${task.cpus} \
      --memory ${plinkMemMb} \
      --out qc/metrics
    """

    stub:
    """
    mkdir -p qc
    touch qc/clean.pgen qc/clean.pvar qc/clean.psam qc/metrics.afreq qc/metrics.hardy
    """
}

process PCA_AND_RELATEDNESS {
    tag "${params.cohort_id}"
    cpus params.cpus
    memory params.plink_memory
    container params.plink2_image

    input:
    path qc

    output:
    path 'structure'

    script:
    def plinkMemMb = Math.max(1024, (int) (task.memory.toMega() * 0.85))
    """
    set -euo pipefail
    mkdir -p structure
    n_qc_samples=\$(awk '!/^#/ && NF > 0 { c++ } END { print c + 0 }' qc/clean.psam)
    ld_args=(--indep-pairwise 500kb 1 0.2)
    if [ "\${n_qc_samples}" -lt 50 ]; then
      echo "WARNING: Small cohort (N=\${n_qc_samples} < 50); passing --bad-ld for LD pruning" >&2
      ld_args+=(--bad-ld)
    fi
    plink2 --pfile qc/clean \
      "\${ld_args[@]}" \
      --threads ${task.cpus} \
      --memory ${plinkMemMb} \
      --out structure/prune

    test -s structure/prune.prune.in
    n_pruned=\$(wc -l < structure/prune.prune.in | tr -d ' ')

    plink2 --pfile qc/clean \
      --extract structure/prune.prune.in \
      --king-cutoff ${params.king_cutoff} \
      --threads ${task.cpus} \
      --memory ${plinkMemMb} \
      --out structure/king

    n_unrelated=\$(awk '!/^#/ && NF > 0 { c++ } END { print c + 0 }' structure/king.king.cutoff.in.id)
    if [ "\${n_unrelated}" -lt 10 ]; then
      echo "Too few unrelated samples (\${n_unrelated}) remained after KING cutoff ${params.king_cutoff}" >&2
      exit 1
    fi

    max_pcs_by_n=\$((n_unrelated - 2))
    max_pcs_by_v=\$((n_pruned - 1))
    effective_pcs=${params.n_pcs}
    if [ "\${effective_pcs}" -gt "\${max_pcs_by_n}" ]; then effective_pcs="\${max_pcs_by_n}"; fi
    if [ "\${effective_pcs}" -gt "\${max_pcs_by_v}" ]; then effective_pcs="\${max_pcs_by_v}"; fi
    if [ "\${effective_pcs}" -lt 1 ]; then effective_pcs=1; fi
    printf '%s\n' "\${effective_pcs}" > structure/effective-pcs.txt

    if [ "\${n_unrelated}" -lt 5000 ]; then
      pca_args=(--pca "\${effective_pcs}")
    else
      pca_args=(--pca approx "\${effective_pcs}")
    fi
    if [ "\${n_unrelated}" -lt 50 ]; then
      echo "WARNING: Small cohort (N_unrelated=\${n_unrelated} < 50); passing --read-freq qc/metrics.afreq for PCA" >&2
      pca_args+=(--read-freq qc/metrics.afreq)
    fi

    plink2 --pfile qc/clean \
      --keep structure/king.king.cutoff.in.id \
      --extract structure/prune.prune.in \
      "\${pca_args[@]}" \
      --threads ${task.cpus} \
      --memory ${plinkMemMb} \
      --out structure/pca
    """

    stub:
    """
    mkdir -p structure
    printf '#FID\tIID\nS1\tS1\n' > structure/king.king.cutoff.in.id
    printf '#FID\tIID\tPC1\nS1\tS1\t0.1\n' > structure/pca.eigenvec
    printf '1\n' > structure/effective-pcs.txt
    """
}

process RUN_LINEAR_GWAS {
    tag "${params.cohort_id}"
    cpus params.cpus
    memory params.plink_memory
    container params.plink2_image

    input:
    path qc
    path structure
    path prepared

    output:
    path 'association'

    script:
    def plinkMemMb = Math.max(1024, (int) (task.memory.toMega() * 0.85))
    """
    set -euo pipefail
    mkdir -p association
    effective_pcs=\$(tr -d '[:space:]' < structure/effective-pcs.txt)
    pc_names=\$(awk -v n="\${effective_pcs}" 'BEGIN { for (i = 1; i <= n; i++) printf "%sPC%d", (i > 1 ? "," : ""), i }')

    plink2 --pfile qc/clean \
      --keep structure/king.king.cutoff.in.id \
      --pheno prepared/phenotype.tsv --pheno-name PHENO1 \
      --covar structure/pca.eigenvec --covar-name "\${pc_names}" \
      --covar-variance-standardize \
      --mac ${params.min_mac} \
      --glm hide-covar \
      --threads ${task.cpus} \
      --memory ${plinkMemMb} \
      --out "association/${params.cohort_id}"

    test -s "association/${params.cohort_id}.PHENO1.glm.linear"
    """

    stub:
    """
    mkdir -p association
    printf '#CHROM\tPOS\tID\tREF\tALT\tP\n1\t1\tv1\tA\tG\t0.5\n' > "association/${params.cohort_id}.PHENO1.glm.linear"
    """
}

process COLLECT_RESULTS {
    tag "${params.cohort_id}"
    cpus 1
    memory '4 GB'
    container params.plot_image

    input:
    path association
    path qc
    path structure
    path prepared

    output:
    path "${params.output_dir}"

    script:
    def paramsJson = groovy.json.JsonOutput.toJson([
        n_pcs: params.n_pcs,
        min_maf: params.min_maf,
        min_mac: params.min_mac,
        min_geno: params.min_geno,
        min_mind: params.min_mind,
        min_hwe: params.min_hwe,
        king_cutoff: params.king_cutoff,
    ])
    """
    set -euo pipefail
    mkdir -p '${params.output_dir}'
    cp "association/${params.cohort_id}.PHENO1.glm.linear" '${params.output_dir}/${params.cohort_id}.sumstats.tsv'
    cp structure/pca.eigenvec '${params.output_dir}/${params.cohort_id}.pcs.tsv'
    cp prepared/phenotype-metrics.tsv '${params.output_dir}/${params.cohort_id}.phenotype-metrics.tsv'
    cp qc/metrics.afreq qc/metrics.hardy '${params.output_dir}/'

    effective_pcs=\$(tr -d '[:space:]' < structure/effective-pcs.txt)
    python3 '${projectDir}/bin/collect_results.py' \
      --sumstats '${params.output_dir}/${params.cohort_id}.sumstats.tsv' \
      --out-dir '${params.output_dir}' \
      --prefix '${params.cohort_id}' \
      --provenance-in prepared/provenance.json \
      --effective-pcs "\${effective_pcs}" \
      --parameters-json '${paramsJson}'
    """

    stub:
    """
    mkdir -p '${params.output_dir}'
    touch \
      '${params.output_dir}/${params.cohort_id}.sumstats.tsv' \
      '${params.output_dir}/${params.cohort_id}.top-hits.tsv' \
      '${params.output_dir}/${params.cohort_id}.manhattan.png' \
      '${params.output_dir}/${params.cohort_id}.qq.png' \
      '${params.output_dir}/${params.cohort_id}.summary.json' \
      '${params.output_dir}/${params.cohort_id}.phenotype-metrics.tsv' \
      '${params.output_dir}/${params.cohort_id}.pcs.tsv' \
      '${params.output_dir}/${params.cohort_id}.provenance.json'
    """
}

workflow {
    if (!params.dap_input_manifest || !params.phenotype_uri || !params.phenotype_column || !params.cohort_id) {
        error 'dap_input_manifest, phenotype_uri, phenotype_column, and cohort_id are required'
    }
    if (!params.dap_output_uri) {
        error 'dap_output_uri is required for project output publishing'
    }
    if (!(params.cohort_id ==~ /[A-Za-z0-9][A-Za-z0-9._-]{0,127}/)) {
        error 'invalid cohort_id'
    }
    def column_pattern = /#?[A-Za-z_][A-Za-z0-9_.-]{0,63}/
    if (!(params.sample_id_column ==~ column_pattern) || !(params.phenotype_column ==~ column_pattern)) {
        error 'invalid phenotype column name'
    }
    if ((params.n_pcs as int) < 1 || (params.n_pcs as int) > 50) {
        error 'n_pcs must be between 1 and 50'
    }
    if ((params.min_maf as double) < 0 || (params.min_maf as double) > 0.5) {
        error 'min_maf must be between 0 and 0.5'
    }
    if ((params.min_mac as int) < 1) {
        error 'min_mac must be at least 1'
    }
    if ((params.min_geno as double) < 0 || (params.min_geno as double) > 1) {
        error 'min_geno must be between 0 and 1'
    }
    if ((params.min_mind as double) < 0 || (params.min_mind as double) > 1) {
        error 'min_mind must be between 0 and 1'
    }
    if ((params.min_hwe as double) < 0 || (params.min_hwe as double) > 1) {
        error 'min_hwe must be between 0 and 1'
    }
    if ((params.king_cutoff as double) <= 0 || (params.king_cutoff as double) >= 0.5) {
        error 'king_cutoff must be between 0 and 0.5'
    }

    manifest_ch = Channel.value(file(params.dap_input_manifest, checkIfExists: true))
    phenotypes_ch = Channel.value(file(params.phenotype_uri, checkIfExists: true))

    bundles = READ_BUNDLES(manifest_ch)
    release_inputs = bundles.bundle.map { bundle ->
        def pvcf = bundle.release_assets.pvcf
        def pvcf_index = bundle.release_assets.pvcf_index
        if (!pvcf || !pvcf_index) {
            error 'PLINK quantitative GWAS requires pvcf and pvcf_index release assets'
        }
        if (!bundle.cohorts || bundle.cohorts.size() != 1) {
            error 'PLINK quantitative GWAS requires exactly one resolved cohort pack'
        }
        tuple(file(pvcf.access_uri), file(pvcf_index.access_uri))
    }

    prepared = PREPARE_PHENOTYPE(manifest_ch, phenotypes_ch)
    imported = IMPORT_AND_QC(prepared, release_inputs)
    structure = PCA_AND_RELATEDNESS(imported.qc)
    association = RUN_LINEAR_GWAS(imported.qc, structure, imported.prepared)
    results = COLLECT_RESULTS(association, imported.qc, structure, imported.prepared)
    WRITE_RESULTS(results)
}
