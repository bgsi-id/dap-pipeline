nextflow.enable.dsl = 2

/*
 * IQ-TREE phylogenetic tree inference (standalone alignment pipeline)
 *
 * Uploaded multi-FASTA (or PHYLIP) alignment
 *   -> streaming validation (N >= 4 unique equal-length taxa)
 *   -> optional snp-sites extraction + invariant-site counts (-fconst)
 *   -> IQ-TREE maximum-likelihood inference on cpu-amd64-ondemand (<= 32 GB RAM)
 *   -> adaptive SVG / PDF / PNG tree plots + run.json provenance
 *
 * All object-store staging and publishing is handled by Nextflow (nf-amazon).
 * Processes never invoke an object-store CLI directly or embed bucket names.
 */

params.dap_input_manifest = null
params.dap_output_uri = null
params.alignment_uri = null
params.analysis_id = null
params.model = 'GTR+G'
params.bootstrap_replicates = 1000
params.fast_mode = false
params.extract_snps = true
params.invariant_sites = null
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


def resolve_invariant_sites(def value) {
    if (value == null || !value.toString().trim()) {
        return ''
    }
    def cleaned = value.toString().replaceAll(/\s+/, '')
    if (!(cleaned ==~ /^\d+,\d+,\d+,\d+$/)) {
        error "invariant_sites must be four comma-separated non-negative integers A,C,G,T (got '${value}')"
    }
    def total = cleaned.split(',').collect { it.toLong() }.sum()
    if (total <= 0L) {
        error "invariant_sites sum must be greater than zero (got '${cleaned}')"
    }
    return cleaned
}


def normalize_output_uri(def value) {
    def text = value?.toString()?.trim()
    if (!text) {
        error 'dap_output_uri is required'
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


process VALIDATE_ALIGNMENT {
    tag "${analysis_id}"
    container params.python_image
    cpus 1
    memory '4 GB'

    input:
    val analysis_id
    path alignment_file, stageAs: 'input_alignment/*'
    val outgroup
    path validate_script

    output:
    path 'validated.aln', emit: alignment
    path 'alignment_format.txt', emit: aln_format
    path 'alignment_stats.json', emit: stats

    script:
    """
    set -euo pipefail
    python3 '${validate_script}' \\
      --input '${alignment_file}' \\
      --out-alignment validated.aln \\
      --out-stats alignment_stats.json \\
      --out-format alignment_format.txt \\
      --outgroup '${outgroup}'
    """

    stub:
    def ogJson = outgroup ? "\"${outgroup}\"" : 'null'
    """
    set -euo pipefail
    printf '>S1\\nACGT\\n>S2\\nACGA\\n>S3\\nTCGT\\n>S4\\nTCGA\\n' > validated.aln
    printf 'fasta\\n' > alignment_format.txt
    printf '{"alignment_length":4,"format":"fasta","is_gzipped":false,"n_taxa":4,"outgroup":%s,"source_name":"stub.fasta","taxa_sha256":"0"}\\n' '${ogJson}' > alignment_stats.json
    """
}


process PREPARE_IQTREE_INPUT {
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
    path validated_aln
    path aln_format_file
    val extract_snps
    val manual_invariant_sites

    output:
    path 'iqtree_input.*', emit: iqtree_input
    path 'fconst.txt', emit: fconst_file
    path 'prep_stats.json', emit: prep_stats
    path "${analysis_id}.snps.fasta", optional: true, emit: snp_alignment

    script:
    def do_extract = extract_snps ? '1' : '0'
    """
    set -euo pipefail
    ALN_FORMAT="\$(tr -d '[:space:]' < '${aln_format_file}')"
    MANUAL_FCONST='${manual_invariant_sites}'
    FINAL_FCONST=""
    SNPS_EXTRACTED="false"
    SNP_SITES="null"

    if [ "\${ALN_FORMAT}" = "fasta" ] && [ "${do_extract}" = "1" ]; then
      if ! snp-sites -m -o '${analysis_id}.snps.fasta' '${validated_aln}'; then
        echo "ERROR: snp-sites detected no polymorphic sites in the alignment; cannot infer a phylogenetic tree." >&2
        exit 1
      fi
      SNP_SITES="\$(awk '/^>/{if (n++) exit; next} {gsub(/[[:space:]]/, ""); len += length(\$0)} END{print len+0}' '${analysis_id}.snps.fasta')"
      if [ "\${SNP_SITES}" -le 0 ]; then
        echo "ERROR: extracted SNP alignment is empty (0 variable sites)." >&2
        rm -f '${analysis_id}.snps.fasta'
        exit 1
      fi
      cp '${analysis_id}.snps.fasta' iqtree_input.fasta
      SNPS_EXTRACTED="true"

      if [ -n "\${MANUAL_FCONST}" ]; then
        FINAL_FCONST="\${MANUAL_FCONST}"
      else
        snp-sites -C '${validated_aln}' > fconst.raw.txt
        AUTO_FCONST="\$(tr -d '[:space:]' < fconst.raw.txt)"
        AUTO_SUM="\$(printf '%s\\n' "\${AUTO_FCONST}" | awk -F',' 'NF==4 && \$0 ~ /^[0-9]+,[0-9]+,[0-9]+,[0-9]+\$/ {print \$1+\$2+\$3+\$4; exit} {print -1}')"
        if [ "\${AUTO_SUM}" -gt 0 ]; then
          FINAL_FCONST="\${AUTO_FCONST}"
        fi
      fi
    else
      if [ "\${ALN_FORMAT}" = "phy" ]; then
        ln -s '${validated_aln}' iqtree_input.phy
      else
        ln -s '${validated_aln}' iqtree_input.fasta
      fi
      FINAL_FCONST="\${MANUAL_FCONST}"
    fi

    printf '%s' "\${FINAL_FCONST}" > fconst.txt
    if [ -n "\${FINAL_FCONST}" ]; then
      printf '{"fconst":"%s","snp_sites":%s,"snps_extracted":%s}\\n' "\${FINAL_FCONST}" "\${SNP_SITES}" "\${SNPS_EXTRACTED}" > prep_stats.json
    else
      printf '{"fconst":null,"snp_sites":%s,"snps_extracted":%s}\\n' "\${SNP_SITES}" "\${SNPS_EXTRACTED}" > prep_stats.json
    fi
    """

    stub:
    """
    set -euo pipefail
    printf '>S1\\nAT\\n>S2\\nAA\\n>S3\\nTT\\n>S4\\nTA\\n' > '${analysis_id}.snps.fasta'
    cp '${analysis_id}.snps.fasta' iqtree_input.fasta
    printf '0,1,1,0' > fconst.txt
    printf '{"fconst":"0,1,1,0","snp_sites":2,"snps_extracted":true}\\n' > prep_stats.json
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
    path iqtree_input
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
      -s '${iqtree_input}'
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
    printf 'IQ-TREE multicore version 2.4.0 for Linux\\nModel of substitution: %s\\nLog-likelihood of the tree: -123.45\\nTotal tree length (sum of branch lengths): 0.12\\n' '${model}' > '${analysis_id}.iqtree'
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
    path aln_stats
    path prep_stats
    path render_script
    path summary_script

    output:
    path "results/${analysis_id}.tree.svg", emit: tree_svg
    path "results/${analysis_id}.tree.pdf", emit: tree_pdf
    path "results/${analysis_id}.tree.png", emit: tree_png
    path 'results/run.json', emit: run_json

    script:
    """
    set -euo pipefail
    PLOT_TMP="\$(mktemp -d "\${TMPDIR:-/tmp}/iqtree-plot.XXXXXX")"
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
      --alignment-stats '${aln_stats}' \\
      --prep-stats '${prep_stats}' \\
      --plot-stats plot_stats.json \\
      --iqtree-report '${iqtree_report}' \\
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
    printf '{"analysis_id":"%s","pipeline":"iqtree-phylogeny"}\\n' '${analysis_id}' > results/run.json
    """
}


workflow {
    def outputUri = normalize_output_uri(params.dap_output_uri)
    if (!params.alignment_uri || !params.alignment_uri.toString().trim()) {
        error 'alignment_uri is required (select a project multi-FASTA alignment file)'
    }

    def ALLOWED_MODELS = ['GTR+G', 'GTR+F+G4', 'HKY+G', 'JC+G', 'MFP']
    def MAX_IQTREE_CPUS = 16
    def MAX_IQTREE_MEMORY_GB = 32

    def analysisId = safe_identifier(params.analysis_id, 'analysis_id', true)
    def model = resolve_model(params.model, ALLOWED_MODELS)
    def bootstrapReplicates = resolve_bootstrap(params.bootstrap_replicates)
    def fastMode = resolve_bool(params.fast_mode, false, 'fast_mode')
    def extractSnps = resolve_bool(params.extract_snps, true, 'extract_snps')
    def invariantSites = resolve_invariant_sites(params.invariant_sites)
    def outgroup = safe_identifier(params.outgroup, 'outgroup', false)

    // Validate compute bounds eagerly before staging large alignments.
    bounded_iqtree_cpus(params.iqtree_max_cpus, MAX_IQTREE_CPUS)
    bounded_iqtree_memory_gb(params.iqtree_memory_gb, 1, MAX_IQTREE_MEMORY_GB)

    def metaPayload = [
        version: '0.1.1',
        analysis_id: analysisId,
        model: model,
        bootstrap_replicates: bootstrapReplicates,
        fast_mode: fastMode,
        extract_snps: extractSnps,
    ]
    def metaB64 = groovy.json.JsonOutput.toJson(metaPayload).getBytes('UTF-8').encodeBase64().toString()

    alignment_ch = file(params.alignment_uri.toString().trim(), checkIfExists: true)
    validate_script = file("${projectDir}/bin/validate_alignment.py", checkIfExists: true)
    render_script = file("${projectDir}/bin/render_tree.py", checkIfExists: true)
    summary_script = file("${projectDir}/bin/build_run_summary.py", checkIfExists: true)

    validated = VALIDATE_ALIGNMENT(analysisId, alignment_ch, outgroup, validate_script)
    prepared = PREPARE_IQTREE_INPUT(
        outputUri,
        analysisId,
        validated.alignment,
        validated.aln_format,
        extractSnps,
        invariantSites,
    )
    inferred = RUN_IQTREE(
        outputUri,
        analysisId,
        prepared.iqtree_input,
        prepared.fconst_file,
        model,
        bootstrapReplicates,
        fastMode,
        outgroup,
    )
    RENDER_AND_SUMMARIZE(
        outputUri,
        analysisId,
        metaB64,
        model,
        inferred.treefile,
        inferred.report,
        validated.stats,
        prepared.prep_stats,
        render_script,
        summary_script,
    )
}
