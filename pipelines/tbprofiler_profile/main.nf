nextflow.enable.dsl = 2

/*
 * TB-Profiler resistance and lineage profiling
 *
 * governed WGS FASTQ (Illumina paired/single-end, or ONT Nanopore / PacBio single-end)
 *   -> tb-profiler profile (selectable latest v7.0.1 WHO v3 or legacy v3.0.8)
 *   -> BAM (+ BAI) + VCF + coverage/<sample>.lowcov.bed.gz + resistance/lineage reports
 *   -> batch collate (latest) + deterministic results/run.json
 *
 * Supports three mutually exclusive input modes:
 *   1. dap_input_manifest (governed dataset/cohort pack)
 *   2. fastq_dir_uri (project FASTQ folder, auto-pairing Illumina R1/R2)
 *   3. reads_r1_uri (+ optional reads_r2_uri) (single uploaded project isolate)
 *
 * All object-store inputs and published outputs are handled by Nextflow.
 * Processes do not invoke an object-store CLI.
 */

params.dap_input_manifest = null
params.dap_output_uri = null
params.fastq_dir_uri = null
params.reads_r1_uri = null
params.reads_r2_uri = null
params.sample_name = null
params.batch_id = null
params.tbprofiler_version = 'latest'
params.platform = 'illumina'
params.call_whole_genome = true
params.generate_itol = true
params.min_depth = 10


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


def resolve_min_depth(def value) {
    if (value == null || !value.toString().trim()) {
        return 10
    }
    def raw = value.toString().trim()
    if (!raw.isInteger()) {
        error "min_depth must be an integer between 1 and 1000 (got '${value}')"
    }
    def parsed = raw.toInteger()
    if (parsed < 1 || parsed > 1000) {
        error "min_depth must be an integer between 1 and 1000 (got '${parsed}')"
    }
    return parsed
}


def resolve_version_profile(def value) {
    def profile = (value == null ? 'latest' : value.toString().trim().toLowerCase()) ?: 'latest'
    if (!(profile in ['latest', 'legacy'])) {
        error "tbprofiler_version must be 'latest' or 'legacy' (got '${value}')"
    }
    return profile
}


def resolve_platform(def value, String versionProfile) {
    def plat = (value == null ? 'illumina' : value.toString().trim().toLowerCase()) ?: 'illumina'
    if (!(plat in ['illumina', 'nanopore', 'pacbio'])) {
        error "platform must be 'illumina', 'nanopore', or 'pacbio' (got '${value}')"
    }
    if (versionProfile == 'legacy' && plat == 'pacbio') {
        error "platform 'pacbio' requires tbprofiler_version 'latest' (legacy v3.0.8 supports 'illumina' and 'nanopore' only)"
    }
    return plat
}


def selected_tbprofiler_image(String versionProfile) {
    def image = versionProfile == 'legacy' ? params.tbprofiler_legacy_image : params.tbprofiler_image
    if (!image?.toString()?.trim()) {
        error "Container image for tbprofiler_version '${versionProfile}' is not configured"
    }
    return image.toString().trim()
}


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
    cleaned = cleaned.replaceAll(/\.{2,}/, '_')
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
    records.eachWithIndex { rec, idx ->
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
        labeled.add(rec + [sample_label: finalLabel])
    }
    return labeled
}


def normalize_input_uri(def value, String label) {
    def text = value?.toString()?.trim()
    if (!text) {
        return null
    }
    if (text.find(/[\x00-\x1f\x7f]/) != null) {
        error "${label} must not contain control characters"
    }
    if (text.split('/').any { seg -> seg == '..' }) {
        error "${label} must not contain parent-directory segments"
    }
    return text
}


def strip_fastq_extension(String name) {
    return name.replaceFirst(/(?i)(\.fastq|\.fq)(\.gz)?$/, '')
}


def derive_sample_name_from_uri(String uri) {
    def tokens = uri.tokenize('/')
    if (!tokens) {
        return null
    }
    def baseName = tokens.last()
    def stripped = strip_fastq_extension(baseName)
        .replaceFirst(/(?i)(?:_R?1(?:_001)?)$/, '')
    return sanitize_sample_label(stripped)
}


def glob_existing_files(String pattern) {
    def matched = files(pattern)
    def items = (matched instanceof Collection) ? matched : (matched ? [matched] : [])
    return items
        .findAll { it != null && !it.name.contains('*') && it.exists() && !it.isDirectory() }
        .sort { it.toUriString() }
}


def classify_illumina_mate(String stem) {
    def explicitMatch = (stem =~ /^(.*?)(?i:_R([12])(?:_001)?)$/)
    if (explicitMatch.matches()) {
        def base = explicitMatch.group(1)
        if (base) {
            return [kind: 'r' + explicitMatch.group(2), base_stem: base, full_stem: stem]
        }
    }
    def numMatch = (stem =~ /^(.+)_([12])$/)
    if (numMatch.matches()) {
        return [kind: 'num' + numMatch.group(2), base_stem: numMatch.group(1), full_stem: stem]
    }
    return [kind: 'se', base_stem: stem, full_stem: stem]
}


def discover_fastq_folder(String dirUri, String platform) {
    def cleanDir = dirUri.replaceAll(/\/+$/, '')
    if (!cleanDir) {
        error 'fastq_dir_uri must not be empty'
    }
    def seenUris = [] as Set
    def fastqFiles = []
    ['fastq.gz', 'fq.gz', 'fastq', 'fq'].each { ext ->
        glob_existing_files("${cleanDir}/**.${ext}").each { pathObj ->
            if (seenUris.add(pathObj.toUriString())) {
                fastqFiles.add(pathObj)
            }
        }
    }
    fastqFiles = fastqFiles.sort { it.toUriString() }
    if (fastqFiles.isEmpty()) {
        error "No FASTQ files (.fastq.gz, .fq.gz, .fastq, .fq) found under fastq_dir_uri '${cleanDir}'"
    }

    if (platform in ['nanopore', 'pacbio']) {
        return fastqFiles.collect { pathObj ->
            def uriStr = pathObj.toUriString()
            def stem = strip_fastq_extension(pathObj.name)
            [
                sample_id: uriStr,
                preferred_label: sanitize_sample_label(stem) ?: derive_sample_name_from_uri(uriStr),
                reads_r1_uri: uriStr,
                reads_r1_sha256: null,
                reads_r2_uri: null,
                reads_r2_sha256: null,
            ]
        }
    }

    def grouped = [:].withDefault { [r1: [], r2: [], num1: [], num2: [], se: [], base_stem: ''] }
    fastqFiles.each { pathObj ->
        def uriStr = pathObj.toUriString()
        def parentUri = pathObj.parent ? pathObj.parent.toUriString() : cleanDir
        def stem = strip_fastq_extension(pathObj.name)
        def info = classify_illumina_mate(stem)
        def groupKey = "${parentUri}::${info.base_stem}"
        def bucket = grouped[groupKey]
        bucket.base_stem = info.base_stem
        bucket[info.kind].add([uri: uriStr, full_stem: info.full_stem])
    }

    def rawRecords = []
    grouped.keySet().sort().each { groupKey ->
        def bucket = grouped[groupKey]
        def stem = bucket.base_stem
        if (bucket.r1 || bucket.r2) {
            if (bucket.r1.size() > 1) {
                error "Duplicate forward (R1) FASTQ found for sample '${stem}'"
            }
            if (bucket.r2.size() > 1) {
                error "Duplicate reverse (R2) FASTQ found for sample '${stem}'"
            }
            if (bucket.r1.isEmpty() && !bucket.r2.isEmpty()) {
                error "Orphan reverse (R2) FASTQ found without matching R1: ${bucket.r2[0].uri}"
            }
            rawRecords.add([
                sample_id: bucket.r1[0].uri,
                preferred_label: stem,
                reads_r1_uri: bucket.r1[0].uri,
                reads_r1_sha256: null,
                reads_r2_uri: bucket.r2 ? bucket.r2[0].uri : null,
                reads_r2_sha256: null,
            ])
        }
        if (bucket.num1 || bucket.num2) {
            if (bucket.num1.size() > 1) {
                error "Duplicate forward (_1) FASTQ found for sample '${stem}'"
            }
            if (bucket.num2.size() > 1) {
                error "Duplicate reverse (_2) FASTQ found for sample '${stem}'"
            }
            if (bucket.num1.isEmpty() && !bucket.num2.isEmpty()) {
                error "Orphan reverse (_2) FASTQ found without matching _1: ${bucket.num2[0].uri}"
            }
            if (!bucket.num2.isEmpty()) {
                rawRecords.add([
                    sample_id: bucket.num1[0].uri,
                    preferred_label: stem,
                    reads_r1_uri: bucket.num1[0].uri,
                    reads_r1_sha256: null,
                    reads_r2_uri: bucket.num2[0].uri,
                    reads_r2_sha256: null,
                ])
            } else {
                rawRecords.add([
                    sample_id: bucket.num1[0].uri,
                    preferred_label: bucket.num1[0].full_stem,
                    reads_r1_uri: bucket.num1[0].uri,
                    reads_r1_sha256: null,
                    reads_r2_uri: null,
                    reads_r2_sha256: null,
                ])
            }
        }
        bucket.se.each { entry ->
            rawRecords.add([
                sample_id: entry.uri,
                preferred_label: entry.full_stem,
                reads_r1_uri: entry.uri,
                reads_r1_sha256: null,
                reads_r2_uri: null,
                reads_r2_sha256: null,
            ])
        }
    }
    return rawRecords
}


def resolve_input_records(String batchId, String platform) {
    def manifestPath = params.dap_input_manifest?.toString()?.trim()
    def fastqDirUri = normalize_input_uri(params.fastq_dir_uri, 'fastq_dir_uri')
    def r1Uri = normalize_input_uri(params.reads_r1_uri, 'reads_r1_uri')
    def r2Uri = normalize_input_uri(params.reads_r2_uri, 'reads_r2_uri')

    def activeModes = [manifestPath ? 'manifest' : null, fastqDirUri ? 'folder' : null, r1Uri ? 'file' : null].findAll { it != null }
    if (activeModes.size() > 1) {
        error 'Supply only one of dap_input_manifest, fastq_dir_uri, or reads_r1_uri'
    }
    if (activeModes.isEmpty()) {
        if (r2Uri) {
            error 'reads_r2_uri requires reads_r1_uri'
        }
        error 'One of dap_input_manifest, fastq_dir_uri, or reads_r1_uri is required'
    }
    if ((manifestPath || fastqDirUri) && r2Uri) {
        error 'reads_r2_uri can only be paired with reads_r1_uri'
    }

    if (manifestPath) {
        def resolved = new groovy.json.JsonSlurper().parse(file(manifestPath).toFile())
        if (resolved.schema != 'urn:bgsi:dap:resolved-inputs:1' || !(resolved.samples instanceof List)) {
            error 'dap_input_manifest must use resolved-inputs v1 with a samples list'
        }
        def rawRecords = resolved.samples.collect { sample_from_asset(it) }
        if (!rawRecords) {
            error 'No input samples were resolved'
        }
        return [input_mode: 'pack_manifest', raw_records: rawRecords]
    }

    if (fastqDirUri) {
        return [input_mode: 'fastq_folder', raw_records: discover_fastq_folder(fastqDirUri, platform)]
    }

    def explicitSample = params.sample_name?.toString()?.trim()
    def sampleId = explicitSample
        ? safe_component(explicitSample, 'sample_name')
        : (derive_sample_name_from_uri(r1Uri) ?: batchId)
    return [
        input_mode: 'project_files',
        raw_records: [
            [
                sample_id: sampleId,
                preferred_label: sampleId,
                reads_r1_uri: r1Uri,
                reads_r1_sha256: null,
                reads_r2_uri: r2Uri ?: null,
                reads_r2_sha256: null,
            ]
        ],
    ]
}


def encode_summary_meta(String batch_id, String version_profile, String platform, String input_mode, List sample_records, List collated_files, boolean call_whole_genome, boolean generate_itol, int min_depth) {
    def payload = [
        batch_id: batch_id,
        version_profile: version_profile,
        platform: platform,
        input_mode: input_mode,
        call_whole_genome: call_whole_genome,
        generate_itol: version_profile == 'latest' && generate_itol,
        min_depth: min_depth,
        collated: version_profile == 'latest',
        collated_files: collated_files,
        sample_records: sample_records,
    ]
    return groovy.json.JsonOutput.toJson(payload).bytes.encodeBase64().toString()
}


process TBPROFILER_PROFILE {
    tag "${sample_label} (${version_profile}/${platform})"
    container { selected_tbprofiler_image(version_profile) }
    cpus 4
    memory { 12.GB * task.attempt }
    time '4h'
    publishDir path: { "${output_uri}/results/${sample_label}" }, mode: 'copy', overwrite: true, failOnError: true

    input:
    tuple val(sample_id), val(sample_label), path(reads_r1, stageAs: 'input_r1/*'), val(reads_r1_sha256), path(reads_r2, stageAs: 'input_r2/*'), val(reads_r2_sha256), val(single_end), val(version_profile), val(platform), val(call_whole_genome), val(min_depth)
    val output_uri

    output:
    tuple val(sample_id), val(sample_label), path('bam/*.bam'), emit: bam
    tuple val(sample_id), val(sample_label), path('bam/*.bam.bai'), emit: bam_index
    tuple val(sample_id), val(sample_label), path('coverage/*.lowcov.bed.gz'), emit: lowcov_bed
    tuple val(sample_id), val(sample_label), path('coverage/*.coverage_stats.json'), emit: coverage_stats
    tuple val(sample_id), val(sample_label), path('vcf/*.vcf.gz'), emit: vcf
    tuple val(sample_id), val(sample_label), path('results/*.json'), emit: json
    tuple val(sample_id), val(sample_label), path('results/*.csv'), emit: csv
    tuple val(sample_id), val(sample_label), path('results/*.txt'), emit: txt

    script:
    def input_reads = single_end ? "--read1 '${reads_r1}'" : "--read1 '${reads_r1}' --read2 '${reads_r2}'"
    def verify_r1 = reads_r1_sha256 ? "printf '%s  %s\\n' '${reads_r1_sha256}' '${reads_r1}' | sha256sum -c -" : 'true'
    def verify_r2 = (!single_end && reads_r2_sha256) ? "printf '%s  %s\\n' '${reads_r2_sha256}' '${reads_r2}' | sha256sum -c -" : 'true'
    def ram_gb = Math.max(2, (task.memory ? task.memory.toGiga() : 12) - 2)
    def wgs_flag = call_whole_genome ? '--call_whole_genome' : ''
    def caller_flag = (version_profile == 'latest' && platform == 'nanopore') ? '--caller bcftools' : ''
    def run_cmd = version_profile == 'latest'
        ? """
    TB_TMP="\$(mktemp -d "\${TMPDIR:-/tmp}/tbprofiler.XXXXXX")"
    trap 'rm -rf "\${TB_TMP}" profile.log' EXIT
    if ! tb-profiler profile \\
      ${input_reads} \\
      --platform '${platform}' \\
      ${wgs_flag} \\
      ${caller_flag} \\
      --prefix '${sample_label}' \\
      --threads ${task.cpus} \\
      --ram ${ram_gb} \\
      --temp "\${TB_TMP}" \\
      --csv \\
      --txt > profile.log 2>&1; then
      cat profile.log >&2
      if grep -q "Delly failed, skipping" profile.log; then
        echo "WARNING: delly could not estimate library parameters for ${sample_label}; retrying once with --no_delly" >&2
        rm -rf "\${TB_TMP:?}"/* bam vcf results
        tb-profiler profile \\
          ${input_reads} \\
          --platform '${platform}' \\
          ${wgs_flag} \\
          ${caller_flag} \\
          --no_delly \\
          --prefix '${sample_label}' \\
          --threads ${task.cpus} \\
          --ram ${ram_gb} \\
          --temp "\${TB_TMP}" \\
          --csv \\
          --txt
      else
        exit 1
      fi
    else
      cat profile.log
    fi
        """.stripIndent()
        : """
    tb-profiler profile \\
      ${input_reads} \\
      --platform '${platform}' \\
      --prefix '${sample_label}' \\
      --threads ${task.cpus} \\
      --csv \\
      --txt
        """.stripIndent()
    """
    set -euo pipefail
    ${verify_r1}
    ${verify_r2}
    ${run_cmd}
    mkdir -p coverage
    BAM_COUNT=0
    : > cov_totals.txt
    for bam_file in bam/*.bam; do
      [ -e "\${bam_file}" ] || continue
      if [ ! -f "\${bam_file}.bai" ]; then
        samtools index "\${bam_file}"
      fi
      if [ "\${BAM_COUNT}" -eq 0 ] && [ -s "\${bam_file}" ]; then
        BAM_COUNT=1
        samtools depth -aa "\${bam_file}" \\
          | awk -v min_dp='${min_depth}' -v stats_out='cov_totals.txt' '
            BEGIN { in_run=0; run_chr=""; run_s=0; run_e=0; total=0; cov=0; dsum=0 }
            {
              chr=\$1; pos=\$2+0; dp=\$3+0;
              total++; dsum += dp;
              if (dp >= min_dp) {
                cov++;
                if (in_run) { printf "%s\\t%d\\t%d\\n", run_chr, run_s, run_e; in_run=0 }
              } else {
                if (in_run && chr == run_chr && pos == run_e + 1) {
                  run_e = pos
                } else {
                  if (in_run) { printf "%s\\t%d\\t%d\\n", run_chr, run_s, run_e }
                  in_run=1; run_chr=chr; run_s=pos-1; run_e=pos
                }
              }
            }
            END {
              if (in_run) { printf "%s\\t%d\\t%d\\n", run_chr, run_s, run_e }
              printf "%d %d %.0f\\n", total, cov, dsum > stats_out
            }' \\
          | gzip -n -c > 'coverage/${sample_label}.lowcov.bed.gz'
      fi
    done
    if [ "\${BAM_COUNT}" -eq 0 ]; then
      : | gzip -n -c > 'coverage/${sample_label}.lowcov.bed.gz'
    fi
    python3 -c "import json, pathlib
raw = pathlib.Path('cov_totals.txt').read_text().strip().split()
total = int(raw[0]) if len(raw) == 3 else 0
cov = int(raw[1]) if len(raw) == 3 else 0
dsum = float(raw[2]) if len(raw) == 3 else 0.0
payload = {
    'sample_label': '${sample_label}',
    'min_depth': int('${min_depth}'),
    'genome_length': total if total > 0 else None,
    'covered_ge_min_depth_bp': cov if total > 0 else None,
    'lowcov_bp': (total - cov) if total > 0 else None,
    'breadth_ge_min_depth_pct': round(100.0 * cov / total, 4) if total > 0 else None,
    'mean_depth': round(dsum / total, 2) if total > 0 else None,
}
print(json.dumps(payload, indent=2))" > 'coverage/${sample_label}.coverage_stats.json'
    """

    stub:
    def stub_json = version_profile == 'latest'
        ? "{\"id\":\"${sample_label}\",\"drtype\":\"Susceptible\",\"main_lineage\":\"lineage2\",\"sub_lineage\":\"lineage2.2.1\",\"pipeline\":{\"software_version\":\"7.0.1\",\"db_version\":{\"name\":\"who_v3\"}}}"
        : "{\"id\":\"${sample_label}\",\"drtype\":\"Susceptible\",\"main_lin\":\"lineage2\",\"sublin\":\"lineage2.2.1\",\"tbprofiler_version\":\"3.0.8\",\"db_version\":{\"name\":\"tbdb\"}}"
    def stub_vcf = version_profile == 'latest' ? "vcf/${sample_label}.vcf.gz" : "vcf/${sample_label}.targets.csq.vcf.gz"
    """
    set -euo pipefail
    mkdir -p bam vcf results coverage
    touch 'bam/${sample_label}.bam' 'bam/${sample_label}.bam.bai' '${stub_vcf}'
    : | gzip -n -c > 'coverage/${sample_label}.lowcov.bed.gz'
    printf '{"sample_label":"%s","min_depth":%s,"genome_length":4411532,"covered_ge_min_depth_bp":4411532,"lowcov_bp":0,"breadth_ge_min_depth_pct":100.0,"mean_depth":45.0}\\n' '${sample_label}' '${min_depth}' > 'coverage/${sample_label}.coverage_stats.json'
    printf '%s\\n' '${stub_json}' > 'results/${sample_label}.results.json'
    printf 'sample,lineage\\n%s,lineage2\\n' '${sample_label}' > 'results/${sample_label}.results.csv'
    printf 'Sample: %s\\n' '${sample_label}' > 'results/${sample_label}.results.txt'
    """
}


process COLLECT_RUN_SUMMARY {
    tag "${batch_id} (${version_profile})"
    container { selected_tbprofiler_image(version_profile) }
    cpus 1
    memory '2 GB'
    publishDir path: { "${output_uri}" }, mode: 'copy', overwrite: true, failOnError: true

    input:
    val output_uri
    val batch_id
    val version_profile
    val platform
    val input_mode
    val call_whole_genome
    val generate_itol
    val min_depth
    val sample_records
    path result_jsons, stageAs: 'input_results/*'
    path coverage_jsons, stageAs: 'input_coverage/*'
    path summary_script

    output:
    path 'results/run.json', emit: run_json
    path 'results/qc_summary.csv', emit: qc_summary
    path 'results/tbprofiler.csv', optional: true, emit: collated_csv
    path 'results/tbprofiler.txt', optional: true, emit: collated_txt
    path 'results/tbprofiler.variants.csv', optional: true, emit: collated_variants_csv
    path 'results/tbprofiler.variants.txt', optional: true, emit: collated_variants_txt
    path 'results/itol/*.itol.txt', optional: true, emit: itol_annotations

    script:
    def expected_collated = version_profile == 'latest'
        ? ['results/tbprofiler.csv', 'results/tbprofiler.txt', 'results/tbprofiler.variants.csv', 'results/tbprofiler.variants.txt']
        : []
    def encoded_meta = encode_summary_meta(batch_id, version_profile, platform, input_mode, sample_records, expected_collated, call_whole_genome, generate_itol, min_depth)
    def itol_flag = generate_itol ? '--itol' : ''
    def itol_move = generate_itol
        ? """
    mkdir -p results/itol
    for itol_file in tbprofiler.*.itol.txt; do
      [ -e "\${itol_file}" ] || continue
      mv "\${itol_file}" "results/itol/\${itol_file}"
    done
        """.stripIndent()
        : ''
    def collate_cmd = version_profile == 'latest'
        ? """
    TB_TMP="\$(mktemp -d "\${TMPDIR:-/tmp}/tbprofiler-collate.XXXXXX")"
    trap 'rm -rf "\${TB_TMP}"' EXIT
    tb-profiler collate --prefix tbprofiler --dir input_results --format txt --temp "\${TB_TMP}" ${itol_flag}
    tb-profiler collate --prefix tbprofiler --dir input_results --format csv --temp "\${TB_TMP}"
    mv tbprofiler.txt results/tbprofiler.txt
    mv tbprofiler.csv results/tbprofiler.csv
    if [ -f tbprofiler.variants.txt ]; then
      mv tbprofiler.variants.txt results/tbprofiler.variants.txt
    fi
    if [ -f tbprofiler.variants.csv ]; then
      mv tbprofiler.variants.csv results/tbprofiler.variants.csv
    fi
    ${itol_move}
    test -s results/tbprofiler.txt
    test -s results/tbprofiler.csv
        """.stripIndent()
        : ''
    def collated_arg = version_profile == 'latest' ? '--collated-csv results/tbprofiler.csv' : ''
    """
    set -euo pipefail
    mkdir -p results
    ${collate_cmd}
    python3 '${summary_script}' \\
      --meta-b64 '${encoded_meta}' \\
      --results-dir input_results \\
      --coverage-dir input_coverage \\
      ${collated_arg} \\
      --qc-csv results/qc_summary.csv \\
      --output results/run.json
    """

    stub:
    def expected_collated = version_profile == 'latest'
        ? ['results/tbprofiler.csv', 'results/tbprofiler.txt', 'results/tbprofiler.variants.csv', 'results/tbprofiler.variants.txt']
        : []
    def encoded_meta = encode_summary_meta(batch_id, version_profile, platform, input_mode, sample_records, expected_collated, call_whole_genome, generate_itol, min_depth)
    def stub_itol = generate_itol ? "mkdir -p results/itol\n    printf 'DATASET_COLORSTRIP\\n' > results/itol/tbprofiler.lineage.itol.txt" : ''
    def stub_collate = version_profile == 'latest'
        ? """
    printf 'sample\\tdrtype\\n' > results/tbprofiler.txt
    printf 'sample,drtype\\n' > results/tbprofiler.csv
    printf 'sample\\tvariant\\n' > results/tbprofiler.variants.txt
    printf 'sample,variant\\n' > results/tbprofiler.variants.csv
    ${stub_itol}
        """.stripIndent()
        : ''
    def collated_arg = version_profile == 'latest' ? '--collated-csv results/tbprofiler.csv' : ''
    """
    set -euo pipefail
    mkdir -p results
    ${stub_collate}
    python3 '${summary_script}' \\
      --meta-b64 '${encoded_meta}' \\
      --results-dir input_results \\
      --coverage-dir input_coverage \\
      ${collated_arg} \\
      --qc-csv results/qc_summary.csv \\
      --output results/run.json
    """
}


workflow {
    def outputUri = normalize_output_uri(params.dap_output_uri)
    def batchId = safe_component(params.batch_id, 'batch_id')
    def versionProfile = resolve_version_profile(params.tbprofiler_version)
    def platform = resolve_platform(params.platform, versionProfile)
    def callWholeGenome = resolve_bool(params.call_whole_genome, true, 'call_whole_genome')
    def generateItol = resolve_bool(params.generate_itol, true, 'generate_itol')
    def minDepth = resolve_min_depth(params.min_depth)
    if (callWholeGenome && versionProfile == 'legacy') {
        log.warn "call_whole_genome is only supported for tbprofiler_version 'latest'; running legacy v3.0.8 with call_whole_genome=false"
        callWholeGenome = false
    }
    selected_tbprofiler_image(versionProfile)

    def resolvedInput = resolve_input_records(batchId, platform)
    def inputMode = resolvedInput.input_mode
    def rawRecords = resolvedInput.raw_records

    def sampleIds = rawRecords.collect { it.sample_id }
    if (sampleIds.any { !it } || sampleIds.toSet().size() != sampleIds.size()) {
        error 'Input sample IDs must be present and unique'
    }

    def records = assign_sample_labels(rawRecords)

    if (platform in ['nanopore', 'pacbio']) {
        def pairedInvalid = records.find { rec -> rec.reads_r2_uri }
        if (pairedInvalid) {
            error "Sample ${pairedInvalid.sample_label} supplies fastq_r2, which is not valid for single-end platform '${platform}'"
        }
    }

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
            versionProfile,
            platform,
            callWholeGenome,
            minDepth,
        )
    }

    profiled = TBPROFILER_PROFILE(sample_inputs, outputUri)
    summary_records = profiled.json
        .map { sample_id, sample_label, _json -> [sample_id: sample_id, sample_label: sample_label] }
        .collect(flat: false)
    result_json_files = profiled.json
        .map { _sample_id, _sample_label, json_file -> json_file }
        .collect()
    coverage_json_files = profiled.coverage_stats
        .map { _sample_id, _sample_label, cov_file -> cov_file }
        .collect()
    summary_script = file("${projectDir}/bin/build_run_summary.py", checkIfExists: true)

    COLLECT_RUN_SUMMARY(outputUri, batchId, versionProfile, platform, inputMode, callWholeGenome, generateItol, minDepth, summary_records, result_json_files, coverage_json_files, summary_script)
}
