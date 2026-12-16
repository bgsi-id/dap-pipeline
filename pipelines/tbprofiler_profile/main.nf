nextflow.enable.dsl = 2

/*
 * TB-Profiler resistance and lineage profiling
 *
 * governed WGS FASTQ (paired- or single-end) -> tb-profiler profile
 *   -> BAM (+ BAI) + VCF + resistance/lineage JSON, CSV, and TXT summaries
 *
 * All object-store inputs and published outputs are handled by Nextflow.
 * Processes do not invoke an object-store CLI.
 */

params.dap_input_manifest = null
params.dap_output_uri = null
params.batch_id = null


def normalize_output_uri(def value) {
    def text = value?.toString()?.trim()
    if (!text) {
        error 'dap_output_uri is required'
    }
    if (text.find(/[\x00-\x1f\x7f]/) != null) {
        error 'dap_output_uri must not contain control characters'
    }
    def stripped = text.replaceAll(/\/+$/, '')
    if (!stripped || (stripped ==~ /^[A-Za-z][A-Za-z0-9+.-]*:$/) || stripped.split('/').any { seg -> seg == '..' }) {
        error 'dap_output_uri must be a valid destination without parent-directory segments'
    }
    return stripped
}


def safe_component(def value, String label) {
    def text = value?.toString()?.trim()
    if (!text || !(text ==~ /^[A-Za-z0-9][A-Za-z0-9._-]{0,127}$/) || text.contains('..')) {
        error "${label} must start with A-Z, a-z, or 0-9, contain only A-Z, a-z, 0-9, dot, underscore or hyphen (max 128 chars), and must not contain '..'"
    }
    return text
}


def sanitize_sample_label(def raw) {
    def text = raw?.toString()?.trim()
    if (!text) {
        return null
    }
    def cleaned = text.replaceAll(/[^A-Za-z0-9._-]+/, '_')
    while (cleaned.contains('..')) {
        cleaned = cleaned.replace('..', '_')
    }
    cleaned = cleaned.replaceAll(/^[^A-Za-z0-9]+/, '')
    if (!cleaned) {
        return null
    }
    if (cleaned.length() > 128) {
        cleaned = cleaned.substring(0, 128)
    }
    return cleaned
}


def short_id_hash(String value) {
    def digest = java.security.MessageDigest.getInstance('SHA-256').digest(value.getBytes('UTF-8'))
    return digest.encodeHex().toString().substring(0, 8)
}


def normalize_sha256(def value, String label) {
    def text = value?.toString()?.trim()
    if (!text) {
        return null
    }
    def lower = text.toLowerCase()
    if (lower.startsWith('sha256:')) {
        lower = lower.substring(7)
    }
    if (!(lower ==~ /^[0-9a-f]{64}$/)) {
        error "${label} must be a 64-character hexadecimal SHA-256 digest"
    }
    return lower
}


def validate_staged_filename(def pathObj, String label) {
    def name = pathObj.getName()
    if (!name || name.contains("'") || name.find(/[\x00-\x1f\x7f]/) != null) {
        error "${label} has an unsupported filename: ${name}"
    }
    return pathObj
}


def sample_from_asset(def sample) {
    def assets = (sample.assets ?: []).findAll { asset -> asset?.role }.collectEntries { asset ->
        [(asset.role.toString().trim().toLowerCase()): asset]
    }
    def sampleId = sample.id?.toString()?.trim()
    if (!sampleId || !assets.fastq_r1) {
        error 'Each resolved sample requires id and a fastq_r1 asset'
    }
    def preferredLabel = sample.source_alias?.toString()?.trim()
        ?: sample.display_name?.toString()?.trim()
        ?: sampleId
    def r1Uri = assets.fastq_r1.access_uri?.toString()?.trim()
    if (!r1Uri) {
        error "Sample ${sampleId} requires a fastq_r1 access_uri"
    }
    def r2Uri = assets.fastq_r2?.access_uri?.toString()?.trim()
    return [
        sample_id: sampleId,
        preferred_label: preferredLabel,
        reads_r1_uri: r1Uri,
        reads_r1_sha256: normalize_sha256(assets.fastq_r1.sha256, "Sample ${sampleId} fastq_r1 sha256"),
        reads_r2_uri: r2Uri ?: null,
        reads_r2_sha256: r2Uri ? normalize_sha256(assets.fastq_r2?.sha256, "Sample ${sampleId} fastq_r2 sha256") : null,
    ]
}


def assign_sample_labels(List records) {
    def baseLabels = records.collect { rec ->
        sanitize_sample_label(rec.preferred_label) ?: sanitize_sample_label(rec.sample_id)
    }
    def counts = [:].withDefault { 0 }
    baseLabels.each { label ->
        if (label) {
            counts[label] += 1
        }
    }
    def seenLabels = [] as Set
    def labeled = []
    for (int idx = 0; idx < records.size(); idx++) {
        def rec = records[idx]
        def base = baseLabels[idx]
        if (!base) {
            error "Sample ${rec.sample_id} could not be mapped to a safe identifier"
        }
        def finalLabel = base
        if (counts[base] > 1) {
            def suffix = short_id_hash(rec.sample_id)
            def prefixLimit = Math.max(1, 128 - suffix.length() - 1)
            def prefix = base.length() > prefixLimit ? base.substring(0, prefixLimit) : base
            finalLabel = "${prefix}_${suffix}"
        }
        finalLabel = safe_component(finalLabel, 'sample_label')
        if (!seenLabels.add(finalLabel)) {
            error "Duplicate resolved sample label: ${finalLabel}"
        }
        labeled << (rec + [sample_label: finalLabel])
    }
    return labeled
}


def encode_run_summary(String batch_id, List sample_records) {
    def ordered = sample_records.sort(false) { a, b -> a.sample_label <=> b.sample_label }
    def payload = [
        pipeline: 'tbprofiler-profile',
        batch_id: batch_id,
        samples: ordered.collect { rec -> rec.sample_label },
        sample_map: ordered.collectEntries { rec -> [(rec.sample_label): rec.sample_id] },
    ]
    def summaryJson = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(payload)) + '\n'
    return summaryJson.bytes.encodeBase64().toString()
}


process TBPROFILER_PROFILE {
    tag "${sample_label}"
    container params.tbprofiler_image
    cpus 4
    memory { 12.GB * task.attempt }
    time '4h'
    publishDir "${normalize_output_uri(params.dap_output_uri)}/results/${sample_label}", mode: 'copy', overwrite: true, failOnError: true

    input:
    tuple val(sample_id), val(sample_label), path(reads_r1, stageAs: 'input_r1/*'), val(reads_r1_sha256), path(reads_r2, stageAs: 'input_r2/*'), val(reads_r2_sha256), val(single_end)

    output:
    tuple val(sample_id), val(sample_label), path('bam/*.bam'), emit: bam
    tuple val(sample_id), val(sample_label), path('bam/*.bam.bai'), emit: bam_index
    tuple val(sample_id), val(sample_label), path('vcf/*.vcf.gz'), emit: vcf
    tuple val(sample_id), val(sample_label), path('results/*.json'), emit: json
    tuple val(sample_id), val(sample_label), path('results/*.csv'), emit: csv
    tuple val(sample_id), val(sample_label), path('results/*.txt'), emit: txt

    script:
    def input_reads = single_end ? "--read1 '${reads_r1}'" : "--read1 '${reads_r1}' --read2 '${reads_r2}'"
    def verify_r1 = reads_r1_sha256 ? "printf '%s  %s\\n' '${reads_r1_sha256}' '${reads_r1}' | sha256sum -c -" : 'true'
    def verify_r2 = (!single_end && reads_r2_sha256) ? "printf '%s  %s\\n' '${reads_r2_sha256}' '${reads_r2}' | sha256sum -c -" : 'true'
    """
    set -euo pipefail
    ${verify_r1}
    ${verify_r2}
    tb-profiler profile \
      ${input_reads} \
      --prefix '${sample_label}' \
      --threads ${task.cpus} \
      --csv \
      --txt
    for bam_file in bam/*.bam; do
      [ -e "\${bam_file}" ] || continue
      if [ ! -f "\${bam_file}.bai" ]; then
        samtools index "\${bam_file}"
      fi
    done
    """

    stub:
    """
    set -euo pipefail
    mkdir -p bam vcf results
    touch 'bam/${sample_label}.bam' 'bam/${sample_label}.bam.bai' 'vcf/${sample_label}.targets.csq.vcf.gz'
    printf '{"id":"%s"}\\n' '${sample_label}' > 'results/${sample_label}.results.json'
    printf 'sample,lineage\\n%s,lineage2\\n' '${sample_label}' > 'results/${sample_label}.results.csv'
    printf 'Sample: %s\\n' '${sample_label}' > 'results/${sample_label}.results.txt'
    """
}


process COLLECT_RUN_SUMMARY {
    container params.tbprofiler_image
    cpus 1
    memory '1 GB'
    publishDir "${normalize_output_uri(params.dap_output_uri)}", mode: 'copy', overwrite: true, failOnError: true

    input:
    val batch_id
    val sample_records

    output:
    path 'results/run.json'

    script:
    def encodedSummary = encode_run_summary(batch_id, sample_records)
    """
    set -euo pipefail
    mkdir -p results
    printf '%s' '${encodedSummary}' | base64 -d > results/run.json
    """

    stub:
    def encodedSummary = encode_run_summary(batch_id, sample_records)
    """
    set -euo pipefail
    mkdir -p results
    printf '%s' '${encodedSummary}' | base64 -d > results/run.json
    """
}


workflow {
    if (!params.dap_input_manifest) error 'dap_input_manifest is required'
    normalize_output_uri(params.dap_output_uri)
    if (!params.tbprofiler_image) error 'tbprofiler_image is required'
    def batchId = safe_component(params.batch_id, 'batch_id')

    def resolved = new groovy.json.JsonSlurper().parse(file(params.dap_input_manifest).toFile())
    if (resolved.schema != 'urn:bgsi:dap:resolved-inputs:1' || !(resolved.samples instanceof List)) {
        error 'dap_input_manifest must use resolved-inputs v1 with a samples list'
    }
    def rawRecords = resolved.samples.collect { sample_from_asset(it) }
    if (!rawRecords) error 'No input samples were resolved'

    def sampleIds = rawRecords.collect { it.sample_id }
    if (sampleIds.any { !it } || sampleIds.toSet().size() != sampleIds.size()) {
        error 'Input sample IDs must be present and unique'
    }

    def records = assign_sample_labels(rawRecords)

    sample_inputs = Channel.fromList(records).map { record ->
        def r1File = validate_staged_filename(file(record.reads_r1_uri, checkIfExists: true), "Sample ${record.sample_label} fastq_r1")
        def r2File = record.reads_r2_uri
            ? validate_staged_filename(file(record.reads_r2_uri, checkIfExists: true), "Sample ${record.sample_label} fastq_r2")
            : file("${projectDir}/assets/NO_FILE", checkIfExists: true)
        tuple(
            record.sample_id,
            record.sample_label,
            r1File,
            record.reads_r1_sha256,
            r2File,
            record.reads_r2_sha256,
            !record.reads_r2_uri,
        )
    }

    profiled = TBPROFILER_PROFILE(sample_inputs)
    summary_records = profiled.json
        .map { sample_id, sample_label, _json -> [sample_id: sample_id, sample_label: sample_label] }
        .collect(flat: false)
    COLLECT_RUN_SUMMARY(batchId, summary_records)
}
