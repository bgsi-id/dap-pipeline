nextflow.enable.dsl = 2

/*
 * TB phylogenetic tree (VCF-to-tree)
 *
 * Project folder of TB-Profiler whole-genome VCFs (or governed pack manifest)
 *   -> extract H37Rv reference + single shared PE/PPE + DR-loci BED mask
 *      from TB-Profiler v7.0.1 (applied identically to Illumina and ONT)
 *   -> parallel per-sample bcftools consensus (no bcftools merge across 1,000+ VCFs)
 *   -> concatenate masked consensus -> snp-sites -m / -C (-fconst A,C,G,T)
 *   -> IQ-TREE (-st DNA) on cpu-amd64-ondemand (<= 32 GB RAM, <= 16 vCPU)
 *   -> bundle optional iTOL annotations (existing *.itol.txt or collate *.results.json)
 *   -> adaptive SVG / PDF / PNG tree plots + run.json provenance
 *
 * All object-store staging and publishing is handled by Nextflow (nf-amazon).
 * Processes never invoke an object-store CLI directly or embed bucket names.
 */

params.dap_input_manifest = null
params.dap_output_uri = null
params.vcf_dir_uri = null
params.extra_mask_bed_uri = null
params.analysis_id = null
params.mask_dr_loci = true
params.min_qual = 30
params.model = 'GTR+G'
params.bootstrap_replicates = 1000
params.fast_mode = false
params.include_h37rv_outgroup = false
params.outgroup = null
params.iqtree_max_cpus = 16
params.iqtree_memory_gb = 32
params.iqtree_time = '20h'
params.on_demand_node_selector = 'karpenter.sh/capacity-type=on-demand,dap.bgsi.go.id/runtime-pool=cpu-amd64-ondemand'


def safe_identifier(def value, String label, boolean required = true) {
    def text = value?.toString()?.trim()
    if (!text) {
        if (required) {
            error "${label} is required"
        }
        return ''
    }
    if (text.contains('..') || !(text ==~ /^[A-Za-z0-9][A-Za-z0-9._-]{0,127}$/)) {
        error "${label} must start with an alphanumeric character and contain only A-Z, a-z, 0-9, dot, underscore, or hyphen (no '..')"
    }
    return text
}


def resolve_bool(def value, boolean defaultValue, String label) {
    if (value == null) {
        return defaultValue
    }
    if (value instanceof Boolean) {
        return value
    }
    def normalized = value.toString().trim().toLowerCase()
    if (!normalized) {
        return defaultValue
    }
    if (normalized in ['true', '1', 'yes']) {
        return true
    }
    if (normalized in ['false', '0', 'no']) {
        return false
    }
    error "${label} must be true or false (got '${value}')"
}


def resolve_min_qual(def value) {
    if (value == null || !value.toString().trim()) {
        return 30.0d
    }
    def raw = value.toString().trim()
    if (!raw.isDouble()) {
        error "min_qual must be a non-negative number (got '${value}')"
    }
    def parsed = raw.toDouble()
    if (Double.isNaN(parsed) || Double.isInfinite(parsed) || parsed < 0.0d) {
        error "min_qual must be a non-negative number (got '${value}')"
    }
    return parsed
}


def resolve_model(def value, List allowed) {
    def text = (value == null || !value.toString().trim()) ? 'GTR+G' : value.toString().trim()
    if (!(text in allowed)) {
        error "model must be one of ${allowed.join(', ')} (got '${text}')"
    }
    return text
}


def resolve_bootstrap(def value) {
    if (value == null || !value.toString().trim()) {
        return 1000
    }
    def raw = value.toString().trim()
    if (!raw.isInteger()) {
        error "bootstrap_replicates must be an integer (got '${value}')"
    }
    def count = raw.toInteger()
    if (count != 0 && (count < 1000 || count > 10000)) {
        error "bootstrap_replicates must be 0 (disabled) or between 1000 and 10000 (got ${count})"
    }
    return count
}


def normalize_uri(def value, String label) {
    def text = value?.toString()?.trim()
    if (!text) {
        error "${label} is required"
    }
    return text.replaceAll(/\/+$/, '')
}


def bounded_iqtree_cpus(def requested, int hardMax) {
    def parsed = (requested == null) ? hardMax : requested.toString().trim().toInteger()
    return Math.min(hardMax, Math.max(2, parsed))
}


def bounded_iqtree_memory_gb(def requested, int attempt, int hardMax) {
    def cap = (requested == null) ? hardMax : requested.toString().trim().toInteger()
    def safeCap = Math.min(hardMax, Math.max(4, cap))
    return Math.min(safeCap, 16 * Math.max(1, attempt))
}


def short_hash(String text) {
    def digest = java.security.MessageDigest.getInstance('SHA-256').digest(text.getBytes('UTF-8'))
    return digest.encodeHex().toString().substring(0, 8)
}


def sanitize_label(String raw, String fallbackKey) {
    def cleaned = (raw ?: '').trim()
        .replaceAll(/[^A-Za-z0-9._-]+/, '_')
        .replaceAll(/\.{2,}/, '_')
        .replaceAll(/^[^A-Za-z0-9]+/, '')
        .replaceAll(/_+$/, '')
    if (!cleaned) {
        cleaned = "sample_${short_hash(fallbackKey)}"
    }
    return cleaned.length() > 118 ? cleaned.substring(0, 118) : cleaned
}


def is_wgs_vcf_name(String name) {
    def lower = name.toLowerCase()
    if (!(lower.endsWith('.vcf.gz') || lower.endsWith('.vcf'))) {
        return false
    }
    return !(
        lower.contains('.delly.')
        || lower.contains('.targets.')
        || lower.contains('.csq.')
        || lower.contains('.sv.')
    )
}


def stem_from_vcf_name(String name) {
    def lower = name.toLowerCase()
    if (lower.endsWith('.vcf.gz')) {
        return name.substring(0, name.length() - 7)
    }
    if (lower.endsWith('.vcf')) {
        return name.substring(0, name.length() - 4)
    }
    return name
}


def glob_existing_files(String pattern) {
    def matched = file(pattern)
    def items = (matched instanceof Collection) ? matched : (matched ? [matched] : [])
    return items
        .findAll { it != null && !it.name.contains('*') && it.exists() && !it.isDirectory() }
        .sort { it.toUriString() }
}


def assign_unique_labels(List rawRecords, Set reserved) {
    def used = [] as Set
    used.addAll(reserved)
    def assigned = []
    rawRecords.sort(false) { rec -> rec.sort_key }.each { record ->
        def base = sanitize_label(record.raw_label, record.sample_id)
        def candidate = base
        if (used.contains(candidate)) {
            candidate = (1..(used.size() + 1024)).findResult { suffixIdx ->
                def nextLabel = "${base}_${short_hash(record.sample_id + ':' + suffixIdx)}"
                used.contains(nextLabel) ? null : nextLabel
            }
            if (!candidate) {
                error "Unable to assign a unique sample label for '${record.sample_id}'"
            }
        }
        used.add(candidate)
        assigned.add([
            sample_id: record.sample_id,
            sample_label: candidate,
            vcf_uri: record.vcf_uri,
        ])
    }
    return assigned
}


def resolve_inputs(boolean includeH37Rv, String h37rvTaxon) {
    def hasManifest = params.dap_input_manifest && params.dap_input_manifest.toString().trim()
    def hasFolder = params.vcf_dir_uri && params.vcf_dir_uri.toString().trim()
    if (hasManifest && hasFolder) {
        error 'Supply either dap_input_manifest or vcf_dir_uri, not both'
    }
    if (!hasManifest && !hasFolder) {
        error 'Either dap_input_manifest or vcf_dir_uri is required'
    }

    def rawRecords = []
    def itolFiles = []
    def jsonFiles = []
    def inputMode = ''

    if (hasFolder) {
        inputMode = 'vcf_folder'
        def dirUri = normalize_uri(params.vcf_dir_uri, 'vcf_dir_uri')
        def vcfCandidates = (
            glob_existing_files("${dirUri}/**.vcf.gz") + glob_existing_files("${dirUri}/**.vcf")
        ).findAll { vcfPath -> is_wgs_vcf_name(vcfPath.name) }
        vcfCandidates.each { vcfPath ->
            def uriStr = vcfPath.toUriString()
            rawRecords.add([
                sample_id: uriStr,
                raw_label: stem_from_vcf_name(vcfPath.name),
                vcf_uri: uriStr,
                sort_key: uriStr,
            ])
        }
        itolFiles = glob_existing_files("${dirUri}/**.itol.txt")
        jsonFiles = glob_existing_files("${dirUri}/**.results.json")
    } else {
        inputMode = 'pack_manifest'
        def manifestFile = file(params.dap_input_manifest.toString().trim(), checkIfExists: true)
        def manifest = new groovy.json.JsonSlurper().parse(manifestFile)
        def samples = (manifest?.samples instanceof List) ? manifest.samples : []
        samples.each { sample ->
            if (!sample?.id) {
                error 'Each resolved sample in dap_input_manifest requires an id'
            }
            def assets = (sample.assets ?: []).collectEntries { asset ->
                [(asset.role?.toString()?.toLowerCase()): asset]
            }
            def vcfUri = assets.vcf?.access_uri?.toString()?.trim()
            if (!vcfUri) {
                error "Sample '${sample.id}' is missing required 'vcf' asset"
            }
            def rawLabel = (sample.source_alias ?: sample.display_name ?: sample.name ?: sample.id).toString()
            rawRecords.add([
                sample_id: sample.id.toString(),
                raw_label: rawLabel,
                vcf_uri: vcfUri,
                sort_key: "${sample.id}|${vcfUri}",
            ])
        }
    }

    def reserved = includeH37Rv ? ([h37rvTaxon] as Set) : ([] as Set)
    def records = assign_unique_labels(rawRecords, reserved)
    return [
        input_mode: inputMode,
        records: records,
        itol_files: itolFiles,
        json_files: jsonFiles,
    ]
}


process PREPARE_REFERENCE {
    tag "${analysis_id}"
    container params.tbprofiler_image
    cpus 1
    memory '4 GB'
    publishDir path: { "${output_uri}/results/reference" },
        mode: 'copy',
        overwrite: true,
        failOnError: true,
        pattern: 'shared_mask.bed'

    input:
    val output_uri
    val analysis_id
    val mask_dr_loci
    path extra_mask, stageAs: 'extra_mask_input/*'
    val has_extra_mask
    path prep_ref_script

    output:
    path 'h37rv.fasta', emit: ref_fasta
    path 'h37rv.fasta.fai', emit: ref_fai
    path 'shared_mask.bed', emit: shared_mask
    path 'h37rv.masked.fasta', emit: masked_ref
    path 'chrom_name.txt', emit: chrom_name
    path 'reference_stats.json', emit: stats

    script:
    def dr_flag = mask_dr_loci ? '--mask-dr-loci' : ''
    def extra_flag = has_extra_mask ? "--extra-mask '${extra_mask}'" : ''
    """
    set -euo pipefail
    python3 '${prep_ref_script}' \\
      --out-dir . \\
      ${dr_flag} \\
      ${extra_flag}
    samtools faidx h37rv.fasta
    test -s h37rv.fasta
    test -s h37rv.fasta.fai
    test -s shared_mask.bed
    test -s reference_stats.json
    """

    stub:
    """
    set -euo pipefail
    printf '>Chromosome\\nACGTACGTACGTACGT\\n' > h37rv.fasta
    printf 'Chromosome\\t16\\t12\\t16\\t17\\n' > h37rv.fasta.fai
    printf 'Chromosome\\t0\\t2\\n' > shared_mask.bed
    printf '>H37Rv\\nNNGTACGTACGTACGT\\n' > h37rv.masked.fasta
    printf 'Chromosome\\n' > chrom_name.txt
    printf '{"chromosome":"Chromosome","chromosome_length":16,"mask_dr_loci":%s,"masked_bp":2,"merged_mask_intervals":1}\\n' '${mask_dr_loci}' > reference_stats.json
    """
}


process BUILD_CONSENSUS {
    tag "${sample_label}"
    container params.bcftools_image
    cpus 1
    memory '2 GB'

    input:
    tuple val(sample_id), val(sample_label), path(sample_vcf, stageAs: 'input_vcf/*')
    path ref_fasta
    path ref_fai
    path shared_mask
    path chrom_name_file
    val min_qual

    output:
    path "${sample_label}.consensus.fasta", emit: consensus

    script:
    """
    set -euo pipefail
    CHROM="\$(tr -d '[:space:]' < '${chrom_name_file}')"

    N_SAMPLES="\$(bcftools query -l '${sample_vcf}' | wc -l | tr -d ' ')"
    if [ "\${N_SAMPLES}" -ne 1 ]; then
      echo "ERROR: ${sample_label} (${sample_vcf}) must be a single-sample VCF (found \${N_SAMPLES} sample columns)" >&2
      exit 1
    fi

    : > rename_chrs.txt
    for alias in NC_000962.3 AL123456.3 H37Rv MT_H37Rv Chromosome; do
      if [ "\${alias}" != "\${CHROM}" ]; then
        printf '%s %s\\n' "\${alias}" "\${CHROM}" >> rename_chrs.txt
      fi
    done

    bcftools view -v snps -m2 -M2 -f 'PASS,.' -i '(QUAL="." || QUAL>=${min_qual}) && GT="alt" && GT!="het"' '${sample_vcf}' \\
      | bcftools annotate --rename-chrs rename_chrs.txt -Oz -o filtered.vcf.gz
    bcftools index -f filtered.vcf.gz

    BAD_CHROMS="\$(bcftools index -s filtered.vcf.gz | awk -v c="\${CHROM}" '\$1 != c {print \$1}' | head -n 5 | tr '\\n' ' ')"
    if [ -n "\${BAD_CHROMS}" ]; then
      echo "ERROR: ${sample_label} contains unexpected contig(s): \${BAD_CHROMS}(expected \${CHROM})" >&2
      exit 1
    fi

    bcftools consensus -f '${ref_fasta}' -H A -m '${shared_mask}' -M N filtered.vcf.gz \\
      | awk -v name='${sample_label}' '/^>/{print ">" name; next} {print}' > '${sample_label}.consensus.fasta'
    test -s '${sample_label}.consensus.fasta'
    """

    stub:
    """
    set -euo pipefail
    printf '>%s\\nNNGTACGTACGTACGT\\n' '${sample_label}' > '${sample_label}.consensus.fasta'
    """
}


process EXTRACT_SNP_ALIGNMENT {
    tag "${analysis_id}"
    container params.snp_sites_image
    cpus 2
    memory { "${Math.min(32, 8 * task.attempt)} GB" }
    errorStrategy 'retry'
    maxRetries 2
    publishDir path: { "${output_uri}/results" },
        mode: 'copy',
        overwrite: true,
        failOnError: true,
        pattern: '*.snps.fasta'

    input:
    val output_uri
    val analysis_id
    path consensus_fastas, stageAs: 'cons/*'
    path masked_ref
    val include_h37rv

    output:
    path "${analysis_id}.snps.fasta", emit: snp_alignment
    path 'fconst.txt', emit: fconst_file
    path 'prep_stats.json', emit: prep_stats

    script:
    def add_ref = include_h37rv ? '1' : '0'
    """
    set -euo pipefail
    COHORT_TMP="cohort.masked.fasta"
    trap 'rm -f "\${COHORT_TMP}"' EXIT
    : > "\${COHORT_TMP}"

    LC_ALL=C
    for fa in cons/*.consensus.fasta; do
      cat "\${fa}" >> "\${COHORT_TMP}"
    done
    if [ "${add_ref}" = "1" ]; then
      cat '${masked_ref}' >> "\${COHORT_TMP}"
    fi

    if ! snp-sites -m -o '${analysis_id}.snps.fasta' "\${COHORT_TMP}"; then
      echo "ERROR: snp-sites detected no polymorphic sites across the cohort VCFs; cannot infer a phylogenetic tree." >&2
      exit 1
    fi
    SNP_SITES="\$(awk '/^>/{if (n++) exit; next} {gsub(/[[:space:]]/, ""); len += length(\$0)} END{print len+0}' '${analysis_id}.snps.fasta')"
    if [ "\${SNP_SITES}" -le 0 ]; then
      echo "ERROR: extracted SNP alignment is empty (0 variable sites)." >&2
      rm -f '${analysis_id}.snps.fasta'
      exit 1
    fi

    snp-sites -C "\${COHORT_TMP}" > fconst.raw.txt
    FCONST_CLEAN="\$(tr -d '[:space:]' < fconst.raw.txt)"
    FCONST_SUM="\$(printf '%s\\n' "\${FCONST_CLEAN}" | awk -F',' 'NF==4 && \$0 ~ /^[0-9]+,[0-9]+,[0-9]+,[0-9]+\$/ {print \$1+\$2+\$3+\$4; exit} {print -1}')"
    if [ "\${FCONST_SUM}" -gt 0 ]; then
      printf '%s' "\${FCONST_CLEAN}" > fconst.txt
      printf '{"fconst":"%s","snp_sites":%s,"snps_extracted":true}\\n' "\${FCONST_CLEAN}" "\${SNP_SITES}" > prep_stats.json
    else
      : > fconst.txt
      printf '{"fconst":null,"snp_sites":%s,"snps_extracted":true}\\n' "\${SNP_SITES}" > prep_stats.json
    fi
    """

    stub:
    """
    set -euo pipefail
    printf '>S1\\nAT\\n>S2\\nAA\\n>S3\\nTT\\n>S4\\nTA\\n' > '${analysis_id}.snps.fasta'
    printf '3,3,3,3' > fconst.txt
    printf '{"fconst":"3,3,3,3","snp_sites":2,"snps_extracted":true}\\n' > prep_stats.json
    """
}


process RUN_IQTREE {
    tag "${analysis_id} (${model})"
    container params.iqtree_image
    pod nodeSelector: params.on_demand_node_selector
    cpus { bounded_iqtree_cpus(params.iqtree_max_cpus, 16) }
    memory { "${bounded_iqtree_memory_gb(params.iqtree_memory_gb, task.attempt, 32)} GB" }
    time { params.iqtree_time }
    errorStrategy 'retry'
    maxRetries 2
    publishDir path: { "${output_uri}/results" },
        mode: 'copy',
        overwrite: true,
        failOnError: true,
        pattern: '*.{treefile,nwk,iqtree}'

    input:
    val output_uri
    val analysis_id
    path snp_alignment
    path fconst_file
    val model
    val bootstrap_replicates
    val fast_mode
    val outgroup

    output:
    path "${analysis_id}.treefile", emit: treefile
    path "${analysis_id}.nwk", emit: newick
    path "${analysis_id}.iqtree", emit: report
    path "${analysis_id}.ckp.gz", optional: true, emit: checkpoint

    script:
    def mem_gb = Math.max(2, (task.memory ? task.memory.toGiga() : 16) - 2)
    def use_fast = fast_mode ? '1' : '0'
    def effective_bs = fast_mode ? 0 : bootstrap_replicates
    """
    set -euo pipefail
    IQTREE_BIN="\$(command -v iqtree2 || command -v iqtree3 || command -v iqtree || true)"
    if [ -z "\${IQTREE_BIN}" ]; then
      echo "ERROR: IQ-TREE executable not found in container" >&2
      exit 1
    fi

    FCONST="\$(tr -d '[:space:]' < '${fconst_file}')"
    IQTREE_ARGS=(
      -s '${snp_alignment}'
      -st DNA
      -m '${model}'
      -T AUTO
      --threads-max "${task.cpus}"
      --mem "${mem_gb}G"
      --prefix '${analysis_id}'
    )
    if [ -n "\${FCONST}" ]; then
      IQTREE_ARGS+=( -fconst "\${FCONST}" )
    fi
    if [ "${use_fast}" = "1" ]; then
      IQTREE_ARGS+=( --fast )
    elif [ "${effective_bs}" -ge 1000 ]; then
      IQTREE_ARGS+=( -B "${effective_bs}" )
    fi
    if [ -n '${outgroup}' ]; then
      IQTREE_ARGS+=( -o '${outgroup}' )
    fi

    "\${IQTREE_BIN}" "\${IQTREE_ARGS[@]}"
    test -s '${analysis_id}.treefile'
    cp '${analysis_id}.treefile' '${analysis_id}.nwk'
    """

    stub:
    """
    set -euo pipefail
    printf '((S1:0.01,S2:0.02)98:0.03,(S3:0.01,S4:0.02)95:0.03);\\n' > '${analysis_id}.treefile'
    cp '${analysis_id}.treefile' '${analysis_id}.nwk'
    printf 'IQ-TREE multicore version 2.4.0 for Linux\\nModel of substitution: %s\\nLog-likelihood of the tree: -99.5\\nTotal tree length (sum of branch lengths): 0.12\\n' '${model}' > '${analysis_id}.iqtree'
    """
}


process COLLECT_ITOL_ANNOTATIONS {
    tag "${analysis_id}"
    container params.tbprofiler_image
    cpus 1
    memory '2 GB'
    publishDir path: { "${output_uri}" },
        mode: 'copy',
        overwrite: true,
        failOnError: true,
        pattern: 'results/itol/*.itol.txt'

    input:
    val output_uri
    val analysis_id
    path existing_itol, stageAs: 'in_itol/*'
    val has_existing_itol
    path result_jsons, stageAs: 'in_json/*'
    val has_result_jsons

    output:
    path 'results/itol/*.itol.txt', optional: true, emit: itol_annotations
    path 'itol_manifest.txt', emit: manifest

    script:
    def copy_existing = has_existing_itol ? '1' : '0'
    def run_collate = (!has_existing_itol && has_result_jsons) ? '1' : '0'
    """
    set -euo pipefail
    mkdir -p results/itol
    : > itol_manifest.txt

    if [ "${copy_existing}" = "1" ]; then
      for f in in_itol/*.itol.txt; do
        [ -e "\${f}" ] || continue
        cp "\${f}" "results/itol/\$(basename "\${f}")"
      done
    elif [ "${run_collate}" = "1" ]; then
      TB_TMP="\$(mktemp -d "\${TMPDIR:-/tmp}/tbphy-itol.XXXXXX")"
      trap 'rm -rf "\${TB_TMP}"' EXIT
      if tb-profiler collate --prefix '${analysis_id}' --dir in_json --format txt --itol --temp "\${TB_TMP}"; then
        for f in '${analysis_id}'.*.itol.txt; do
          [ -e "\${f}" ] || continue
          mv "\${f}" "results/itol/\${f}"
        done
      else
        echo "WARNING: tb-profiler collate --itol failed on companion JSON files; continuing without iTOL annotations." >&2
      fi
    fi

    LC_ALL=C
    for f in results/itol/*.itol.txt; do
      [ -e "\${f}" ] || continue
      printf '%s\\n' "\${f}" >> itol_manifest.txt
    done
    """

    stub:
    """
    set -euo pipefail
    mkdir -p results/itol
    : > itol_manifest.txt
    """
}


process RENDER_AND_SUMMARIZE {
    tag "${analysis_id}"
    container params.plot_image
    cpus 1
    memory '4 GB'
    publishDir path: { "${output_uri}" },
        mode: 'copy',
        overwrite: true,
        failOnError: true

    input:
    val output_uri
    val analysis_id
    val meta_b64
    val model
    path treefile
    path iqtree_report
    path ref_stats
    path prep_stats
    path itol_manifest
    path render_script
    path summary_script
    path iqtree_summary_helper, stageAs: 'iqtree_build_run_summary.py'

    output:
    path "results/${analysis_id}.tree.svg", emit: tree_svg
    path "results/${analysis_id}.tree.pdf", emit: tree_pdf
    path "results/${analysis_id}.tree.png", emit: tree_png
    path 'results/run.json', emit: run_json

    script:
    """
    set -euo pipefail
    PLOT_TMP="\$(mktemp -d "\${TMPDIR:-/tmp}/tbphy-plot.XXXXXX")"
    trap 'rm -rf "\${PLOT_TMP}"' EXIT
    export MPLCONFIGDIR="\${PLOT_TMP}"
    export HOME="\${PLOT_TMP}"

    mkdir -p results
    python3 '${render_script}' \\
      --treefile '${treefile}' \\
      --out-prefix 'results/${analysis_id}.tree' \\
      --title '${analysis_id} (${model})' \\
      --out-meta plot_stats.json

    python3 '${summary_script}' \\
      --meta-b64 '${meta_b64}' \\
      --reference-stats '${ref_stats}' \\
      --prep-stats '${prep_stats}' \\
      --plot-stats plot_stats.json \\
      --iqtree-report '${iqtree_report}' \\
      --iqtree-summary-helper '${iqtree_summary_helper}' \\
      --itol-manifest '${itol_manifest}' \\
      --output results/run.json

    test -s 'results/${analysis_id}.tree.svg'
    test -s 'results/${analysis_id}.tree.pdf'
    test -s 'results/${analysis_id}.tree.png'
    test -s results/run.json
    """

    stub:
    """
    set -euo pipefail
    mkdir -p results
    printf '<svg/>\\n' > 'results/${analysis_id}.tree.svg'
    printf '%%PDF-1.4\\n' > 'results/${analysis_id}.tree.pdf'
    printf 'PNG\\n' > 'results/${analysis_id}.tree.png'
    printf '{"analysis_id":"%s","pipeline":"tb-phylogeny"}\\n' '${analysis_id}' > results/run.json
    """
}


workflow {
    def outputUri = normalize_uri(params.dap_output_uri, 'dap_output_uri')

    def ALLOWED_MODELS = ['GTR+G', 'GTR+F+G4', 'HKY+G', 'JC+G', 'MFP']
    def MIN_SAMPLES = 4
    def MAX_IQTREE_CPUS = 16
    def MAX_IQTREE_MEMORY_GB = 32
    def H37RV_TAXON = 'H37Rv'

    def analysisId = safe_identifier(params.analysis_id, 'analysis_id', true)
    def maskDrLoci = resolve_bool(params.mask_dr_loci, true, 'mask_dr_loci')
    def minQual = resolve_min_qual(params.min_qual)
    def model = resolve_model(params.model, ALLOWED_MODELS)
    def bootstrapReplicates = resolve_bootstrap(params.bootstrap_replicates)
    def fastMode = resolve_bool(params.fast_mode, false, 'fast_mode')
    def includeH37Rv = resolve_bool(params.include_h37rv_outgroup, false, 'include_h37rv_outgroup')
    def requestedOutgroup = safe_identifier(params.outgroup, 'outgroup', false)

    bounded_iqtree_cpus(params.iqtree_max_cpus, MAX_IQTREE_CPUS)
    bounded_iqtree_memory_gb(params.iqtree_memory_gb, 1, MAX_IQTREE_MEMORY_GB)

    def resolved = resolve_inputs(includeH37Rv, H37RV_TAXON)
    def records = resolved.records
    if (records.size() < MIN_SAMPLES) {
        error "At least ${MIN_SAMPLES} whole-genome VCF samples are required (found ${records.size()}). Note: .delly., .targets., .csq., and .sv. VCFs are skipped automatically."
    }

    def validTaxa = records.collect { it.sample_label } as Set
    if (includeH37Rv) {
        validTaxa.add(H37RV_TAXON)
    }
    def effectiveOutgroup = requestedOutgroup ?: (includeH37Rv ? H37RV_TAXON : '')
    if (effectiveOutgroup && !validTaxa.contains(effectiveOutgroup)) {
        error "outgroup '${effectiveOutgroup}' does not match any sample label${includeH37Rv ? ' or H37Rv' : ''}"
    }

    def hasExtraMask = params.extra_mask_bed_uri != null && !params.extra_mask_bed_uri.toString().trim().isEmpty()
    extra_mask_ch = hasExtraMask
        ? file(params.extra_mask_bed_uri.toString().trim(), checkIfExists: true)
        : file("${projectDir}/params.example.json", checkIfExists: true)

    prep_ref_script = file("${projectDir}/bin/prepare_reference.py", checkIfExists: true)
    render_script = file("${projectDir}/../iqtree_phylogeny/bin/render_tree.py", checkIfExists: true)
    iqtree_summary_helper = file("${projectDir}/../iqtree_phylogeny/bin/build_run_summary.py", checkIfExists: true)
    summary_script = file("${projectDir}/bin/build_run_summary.py", checkIfExists: true)

    ref = PREPARE_REFERENCE(outputUri, analysisId, maskDrLoci, extra_mask_ch, hasExtraMask, prep_ref_script)

    sample_ch = Channel.fromList(records).map { rec ->
        tuple(rec.sample_id, rec.sample_label, file(rec.vcf_uri, checkIfExists: true))
    }
    cons = BUILD_CONSENSUS(sample_ch, ref.ref_fasta, ref.ref_fai, ref.shared_mask, ref.chrom_name, minQual)
    snps = EXTRACT_SNP_ALIGNMENT(outputUri, analysisId, cons.consensus.collect(), ref.masked_ref, includeH37Rv)
    inferred = RUN_IQTREE(
        outputUri,
        analysisId,
        snps.snp_alignment,
        snps.fconst_file,
        model,
        bootstrapReplicates,
        fastMode,
        effectiveOutgroup,
    )

    def hasItol = !resolved.itol_files.isEmpty()
    def hasJson = !resolved.json_files.isEmpty()
    def dummyFile = file("${projectDir}/params.example.json", checkIfExists: true)
    itol = COLLECT_ITOL_ANNOTATIONS(
        outputUri,
        analysisId,
        hasItol ? resolved.itol_files : [dummyFile],
        hasItol,
        hasJson ? resolved.json_files : [dummyFile],
        hasJson,
    )

    def metaPayload = [
        version: '0.1.0',
        analysis_id: analysisId,
        input_mode: resolved.input_mode,
        mask_dr_loci: maskDrLoci,
        min_qual: minQual,
        model: model,
        bootstrap_replicates: bootstrapReplicates,
        fast_mode: fastMode,
        include_h37rv_outgroup: includeH37Rv,
        outgroup: effectiveOutgroup,
        samples: records.collect { it.sample_label },
        sample_map: records.collectEntries { [(it.sample_label): it.sample_id] },
    ]
    def metaB64 = groovy.json.JsonOutput.toJson(metaPayload).getBytes('UTF-8').encodeBase64().toString()

    RENDER_AND_SUMMARIZE(
        outputUri,
        analysisId,
        metaB64,
        model,
        inferred.treefile,
        inferred.report,
        ref.stats,
        snps.prep_stats,
        itol.manifest,
        render_script,
        summary_script,
        iqtree_summary_helper,
    )
}
