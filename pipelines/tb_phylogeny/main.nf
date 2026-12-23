nextflow.enable.dsl = 2

/*
 * TB phylogenetic tree (VCF-to-tree)
 *
 * Project folder of TB-Profiler whole-genome VCFs (or governed pack manifest)
 *   -> extract H37Rv reference + single shared PE/PPE + DR-loci BED mask
 *      from TB-Profiler v7.0.1 (applied identically to Illumina and ONT)
 *   -> match companion *.lowcov.bed.gz (or compute fallback from *.bam)
 *   -> parallel 4-layer N-masked consensus + fail-soft QC (maxForks 16, no bcftools merge)
 *   -> aggregate QC table (results/qc_summary.csv) before cohort filtering
 *   -> concatenate passing consensus -> snp-sites -m / -C (-fconst A,C,G,T)
 *   -> IQ-TREE (-st DNA) on cpu-amd64-ondemand (<= 32 GB RAM, <= 16 vCPU)
 *   -> snp-dists pairwise matrix + <=5 / <=12 SNP single-linkage clusters
 *   -> iTOL bundle + lineage/DR annotated plots + self-contained .tree.html + run.json
 *
 * All object-store staging and publishing is handled by Nextflow (nf-amazon).
 * Processes never invoke an object-store CLI directly or embed bucket names.
 */

params.dap_input_manifest = null
params.dap_output_uri = null
params.vcf_dir_uri = null
params.extra_mask_bed_uri = null
params.analysis_id = null
params.analysis_mode = 'standard'
params.mask_dr_loci = true
params.min_depth = 10
params.max_missing_pct = 10
params.min_qual = 30
params.model = 'GTR+G'
params.bootstrap_replicates = 1000
params.fast_mode = false
params.include_h37rv_outgroup = false
params.outgroup = null
params.consensus_max_forks = 16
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


def resolve_analysis_mode(def value) {
    def mode = (value == null || !value.toString().trim()) ? 'standard' : value.toString().trim().toLowerCase()
    if (!(mode in ['standard', 'fast'])) {
        error "analysis_mode must be 'standard' or 'fast' (got '${value}')"
    }
    return mode
}


def resolve_min_depth(def value) {
    if (value == null || !value.toString().trim()) {
        return 10
    }
    def raw = value.toString().trim()
    if (!raw.isInteger()) {
        error "min_depth must be an integer between 1 and 100 (got '${value}')"
    }
    def parsed = raw.toInteger()
    if (parsed < 1 || parsed > 100) {
        error "min_depth must be an integer between 1 and 100 (got '${parsed}')"
    }
    return parsed
}


def resolve_max_missing_pct(def value) {
    if (value == null || !value.toString().trim()) {
        return 10.0d
    }
    def raw = value.toString().trim()
    if (!raw.isDouble()) {
        error "max_missing_pct must be a number between 0 and 100 (got '${value}')"
    }
    def parsed = raw.toDouble()
    if (Double.isNaN(parsed) || Double.isInfinite(parsed) || parsed < 0.0d || parsed > 100.0d) {
        error "max_missing_pct must be a number between 0 and 100 (got '${value}')"
    }
    return parsed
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


def strip_known_suffix(String name, List suffixes) {
    def lower = name.toLowerCase()
    def matched = suffixes.find { suffix -> lower.endsWith(suffix) }
    return matched ? name.substring(0, name.length() - matched.length()) : name
}


def stem_from_vcf_name(String name) {
    return strip_known_suffix(name, ['.vcf.gz', '.vcf'])
}


def glob_existing_files(String pattern) {
    def matched = files(pattern)
    def items = (matched instanceof Collection) ? matched : (matched ? [matched] : [])
    return items
        .findAll { it != null && !it.name.contains('*') && it.exists() && !it.isDirectory() }
        .sort { it.toUriString() }
}


def build_companion_index(List paths, List suffixes) {
    def byParentStem = [:]
    def byRootStem = [:]
    def byStemList = [:].withDefault { [] }
    paths.each { p ->
        def uri = p.toUriString()
        def stem = strip_known_suffix(p.name, suffixes)
        def parentUri = p.parent ? p.parent.toUriString() : ''
        def rootUri = (p.parent && p.parent.parent) ? p.parent.parent.toUriString() : ''
        byParentStem["${parentUri}::${stem}"] = uri
        if (rootUri) {
            byRootStem["${rootUri}::${stem}"] = uri
        }
        byStemList[stem].add(uri)
    }
    def byUniqueStem = [:]
    byStemList.each { stem, uris ->
        if (uris.size() == 1) {
            byUniqueStem[stem] = uris[0]
        }
    }
    return [by_parent: byParentStem, by_root: byRootStem, by_unique: byUniqueStem]
}


def lookup_companion_uri(def index, def vcfPath, String rawStem) {
    def parentUri = vcfPath.parent ? vcfPath.parent.toUriString() : ''
    def rootUri = (vcfPath.parent && vcfPath.parent.parent) ? vcfPath.parent.parent.toUriString() : ''
    return index.by_parent["${parentUri}::${rawStem}"]
        ?: (rootUri ? index.by_root["${rootUri}::${rawStem}"] : null)
        ?: index.by_unique[rawStem]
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
        def src = record.lowcov_uri ? 'lowcov_bed' : (record.bam_uri ? 'bam' : 'unavailable')
        assigned.add([
            sample_id: record.sample_id,
            sample_label: candidate,
            vcf_uri: record.vcf_uri,
            lowcov_uri: record.lowcov_uri,
            bam_uri: record.bam_uri,
            depth_mask_source: src,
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
        def lowcovFiles = (
            glob_existing_files("${dirUri}/**.lowcov.bed.gz") + glob_existing_files("${dirUri}/**.lowcov.bed")
        )
        def bamFiles = glob_existing_files("${dirUri}/**.bam")
        def lowcovIdx = build_companion_index(lowcovFiles, ['.lowcov.bed.gz', '.lowcov.bed'])
        def bamIdx = build_companion_index(bamFiles, ['.bam'])

        vcfCandidates.each { vcfPath ->
            def uriStr = vcfPath.toUriString()
            def rawStem = stem_from_vcf_name(vcfPath.name)
            rawRecords.add([
                sample_id: uriStr,
                raw_label: rawStem,
                vcf_uri: uriStr,
                lowcov_uri: lookup_companion_uri(lowcovIdx, vcfPath, rawStem),
                bam_uri: lookup_companion_uri(bamIdx, vcfPath, rawStem),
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
                lowcov_uri: assets.lowcov_bed?.access_uri?.toString()?.trim() ?: null,
                bam_uri: assets.bam?.access_uri?.toString()?.trim() ?: null,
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


process COMPUTE_BAM_LOWCOV {
    tag "${sample_label}"
    container params.tbprofiler_image
    maxForks 16
    cpus 1
    memory '2 GB'

    input:
    tuple val(sample_id), val(sample_label), val(vcf_uri), path(sample_bam, stageAs: 'input_bam/*'), val(min_depth)

    output:
    tuple val(sample_id), val(sample_label), val(vcf_uri), path("${sample_label}.lowcov.bed.gz"), path('depth_source.txt'), emit: resolved

    script:
    """
    set -euo pipefail
    DEPTH_SRC="bam"
    if [ ! -s '${sample_bam}' ]; then
      DEPTH_SRC="unavailable"
      : | gzip -n -c > '${sample_label}.lowcov.bed.gz'
    elif ! samtools depth -aa '${sample_bam}' 2>/dev/null \\
      | awk -v min_dp='${min_depth}' '
        BEGIN { in_run=0; run_chr=""; run_s=0; run_e=0 }
        {
          chr=\$1; pos=\$2+0; dp=\$3+0;
          if (dp >= min_dp) {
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
        }' \\
      | gzip -n -c > '${sample_label}.lowcov.bed.gz'; then
      DEPTH_SRC="unavailable"
      : | gzip -n -c > '${sample_label}.lowcov.bed.gz'
    fi
    printf '%s\\n' "\${DEPTH_SRC}" > depth_source.txt
    """

    stub:
    """
    set -euo pipefail
    printf 'bam\\n' > depth_source.txt
    : | gzip -n -c > '${sample_label}.lowcov.bed.gz'
    """
}


process BUILD_CONSENSUS {
    tag "${sample_label}"
    container params.bcftools_image
    maxForks 16
    cpus 1
    memory '2 GB'

    input:
    tuple val(sample_id), val(sample_label), path(sample_vcf, stageAs: 'input_vcf/*'), path(sample_lowcov, stageAs: 'input_lowcov/*'), val(depth_mask_source)
    path ref_fasta
    path ref_fai
    path shared_mask
    path chrom_name_file
    val min_qual
    val min_depth
    val max_missing_pct

    output:
    path "${sample_label}.consensus.fasta", optional: true, emit: consensus
    path "${sample_label}.qc.json", emit: qc_json

    script:
    """
    set -euo pipefail
    CHROM="\$(tr -d '[:space:]' < '${chrom_name_file}')"
    CHROM_LEN="\$(awk -v c="\${CHROM}" '\$1==c {print \$2; exit}' '${ref_fai}')"
    SHARED_BP="\$(awk '{s+=(\$3-\$2)} END{print s+0}' '${shared_mask}')"
    CALLABLE_BP=\$(( CHROM_LEN - SHARED_BP ))
    [ "\${CALLABLE_BP}" -gt 0 ] || CALLABLE_BP="\${CHROM_LEN}"

    write_qc_json() {
      local status="\$1"
      local src="\$2"
      local breadth="\$3"
      local miss="\$4"
      local lowcov_bp="\$5"
      local ambig_n="\$6"
      local pass_n="\$7"
      local note="\$8"
      awk -v lbl='${sample_label}' -v st="\${status}" -v src="\${src}" \\
          -v br="\${breadth}" -v ms="\${miss}" -v lbp="\${lowcov_bp}" \\
          -v amb="\${ambig_n}" -v ps="\${pass_n}" -v nt="\${note}" '
        function esc(s) { gsub(/\\\\/, "\\\\\\\\", s); gsub(/"/, "\\\\\\"", s); gsub(/[\\r\\n\\t]/, " ", s); return s }
        BEGIN {
          printf "{\\"sample_label\\":\\"%s\\",\\"qc_status\\":\\"%s\\",\\"depth_mask_source\\":\\"%s\\"", esc(lbl), esc(st), esc(src)
          printf ",\\"genome_breadth_pct\\":%s", (br == "null" ? "null" : br)
          printf ",\\"callable_missing_pct\\":%s", (ms == "null" ? "null" : ms)
          printf ",\\"lowcov_bp\\":%s", (lbp == "null" ? "null" : lbp)
          printf ",\\"vcf_ambig_intervals\\":%s", (amb == "null" ? "null" : amb)
          printf ",\\"pass_snps\\":%s", (ps == "null" ? "null" : ps)
          printf ",\\"qc_note\\":\\"%s\\"}\\n", esc(nt)
        }' > '${sample_label}.qc.json'
    }

    if ! N_SAMPLES="\$(bcftools query -l '${sample_vcf}' 2>/dev/null | wc -l | tr -d ' ')"; then
      write_qc_json "FAIL" '${depth_mask_source}' "null" "null" "null" "null" "null" "VCF file is unreadable or corrupted"
      exit 0
    fi
    if [ "\${N_SAMPLES}" -ne 1 ]; then
      write_qc_json "FAIL" '${depth_mask_source}' "null" "null" "null" "null" "null" "VCF must be single-sample (found \${N_SAMPLES} sample columns)"
      exit 0
    fi

    : > rename_chrs.txt
    for alias in NC_000962.3 AL123456.3 H37Rv MT_H37Rv MTb_anc Chromosome; do
      if [ "\${alias}" != "\${CHROM}" ]; then
        printf '%s %s\\n' "\${alias}" "\${CHROM}" >> rename_chrs.txt
      fi
    done

    if ! bcftools annotate --rename-chrs rename_chrs.txt -Oz -o norm.vcf.gz '${sample_vcf}' \\
      || ! bcftools index -f norm.vcf.gz; then
      write_qc_json "FAIL" '${depth_mask_source}' "null" "null" "null" "null" "null" "Failed to normalize contig names or index VCF"
      exit 0
    fi

    BAD_CHROMS="\$(bcftools index -s norm.vcf.gz | awk -v c="\${CHROM}" '\$1 != c {print \$1}' | head -n 5 | tr '\\n' ' ')"
    if [ -n "\${BAD_CHROMS}" ]; then
      write_qc_json "FAIL" '${depth_mask_source}' "null" "null" "null" "null" "null" "Unexpected contig(s) in VCF: \${BAD_CHROMS}(expected \${CHROM})"
      exit 0
    fi

    # Layer 3 + SNP filter: check whether header declares FORMAT/DP before filtering on it.
    HAS_FMT_DP="\$(bcftools view -h norm.vcf.gz | grep -c '^##FORMAT=<ID=DP,' || true)"
    SNP_EXPR='(QUAL="." || QUAL>='"${min_qual}"') && GT="alt" && GT!="het"'
    if [ "\${HAS_FMT_DP}" -gt 0 ]; then
      SNP_EXPR="\${SNP_EXPR}"' && (FMT/DP="." || FMT/DP>='"${min_depth}"')'
    fi

    if ! bcftools view -v snps -m2 -M2 -f 'PASS,.' -i "\${SNP_EXPR}" norm.vcf.gz -Oz -o pass_snps.vcf.gz \\
      || ! bcftools index -f pass_snps.vcf.gz; then
      write_qc_json "FAIL" '${depth_mask_source}' "null" "null" "null" "null" "null" "Failed to filter SNPs with bcftools"
      exit 0
    fi

    bcftools query -f '%CHROM\\t%POS\\t%REF\\n' pass_snps.vcf.gz > pass_keys.tsv
    PASS_SNPS="\$(wc -l < pass_keys.tsv | tr -d ' ')"

    # Any variant/indel/het/low-QUAL/low-DP record omitted from pass_snps is explicitly masked as N.
    bcftools query -f '%CHROM\\t%POS0\\t%POS\\t%REF\\n' norm.vcf.gz \\
      | awk -F'\\t' 'NR==FNR { ok[\$1 ":" \$2 ":" \$3]=1; next } !ok[\$1 ":" \$3 ":" \$4] { len=length(\$4); if (len<1) len=1; printf "%s\\t%d\\t%d\\n", \$1, \$2, \$2+len }' pass_keys.tsv - > vcf_ambig_mask.bed
    VCF_AMBIG_N="\$(wc -l < vcf_ambig_mask.bed | tr -d ' ')"

    # Layer 2: per-sample low-coverage BED normalized to CHROM and clamped to [0, CHROM_LEN].
    : > norm_lowcov.bed
    LOWCOV_BP="null"
    BREADTH_PCT="null"
    if [ '${depth_mask_source}' != "unavailable" ]; then
      (gzip -dc '${sample_lowcov}' 2>/dev/null || cat '${sample_lowcov}') \\
        | awk -v c="\${CHROM}" -v clen="\${CHROM_LEN}" '
          BEGIN { OFS="\\t" }
          /^[[:space:]]*\$/ || /^#/ || /^track / || /^browser / { next }
          NF >= 3 {
            low = tolower(\$1)
            if (\$1 == c || low == "chromosome" || low == "nc_000962.3" || low == "al123456.3" || low == "h37rv" || low == "mt_h37rv" || low == "mtb_anc") {
              s = \$2 + 0; e = \$3 + 0;
              if (s < 0) s = 0;
              if (e > clen) e = clen;
              if (e > s) print c, s, e;
            }
          }' \\
        | LC_ALL=C sort -k1,1 -k2,2n \\
        | awk 'BEGIN{OFS="\\t"; h=0} {if(!h){c=\$1;s=\$2;e=\$3;h=1;next} if(\$1==c && \$2<=e){if(\$3>e)e=\$3} else {print c,s,e;c=\$1;s=\$2;e=\$3}} END{if(h) print c,s,e}' > norm_lowcov.bed
      LOWCOV_BP="\$(awk '{s+=(\$3-\$2)} END{print s+0}' norm_lowcov.bed)"
      BREADTH_PCT="\$(awk -v clen="\${CHROM_LEN}" -v lbp="\${LOWCOV_BP}" 'BEGIN { printf "%.4f", 100.0 * (clen - lbp) / clen }')"
    fi

    # Merge Layer 1 (shared_mask) + Layer 2 (norm_lowcov) + Layer 3 (vcf_ambig_mask).
    cat '${shared_mask}' norm_lowcov.bed vcf_ambig_mask.bed \\
      | awk 'BEGIN{OFS="\\t"} NF>=3 {print \$1, \$2+0, \$3+0}' \\
      | LC_ALL=C sort -k1,1 -k2,2n \\
      | awk 'BEGIN{OFS="\\t"; h=0} {if(!h){c=\$1;s=\$2;e=\$3;h=1;next} if(\$1==c && \$2<=e){if(\$3>e)e=\$3} else {print c,s,e;c=\$1;s=\$2;e=\$3}} END{if(h) print c,s,e}' > combined_mask.bed

    if ! bcftools consensus -f '${ref_fasta}' -H A -m combined_mask.bed -M N pass_snps.vcf.gz \\
      | awk -v name='${sample_label}' '/^>/{print ">" name; next} {print}' > '${sample_label}.consensus.fasta'; then
      rm -f '${sample_label}.consensus.fasta'
      write_qc_json "FAIL" '${depth_mask_source}' "\${BREADTH_PCT}" "null" "\${LOWCOV_BP}" "\${VCF_AMBIG_N}" "\${PASS_SNPS}" "bcftools consensus failed"
      exit 0
    fi

    TOTAL_N_BP="\$(awk '/^>/{next} {s += gsub(/[Nn]/, "")} END{print s+0}' '${sample_label}.consensus.fasta')"
    MISSING_PCT="\$(awk -v tn="\${TOTAL_N_BP}" -v sb="\${SHARED_BP}" -v cb="\${CALLABLE_BP}" 'BEGIN { ex = tn - sb; if (ex < 0) ex = 0; printf "%.4f", 100.0 * ex / cb }')"

    EXCEEDS_MISSING="\$(awk -v ms="\${MISSING_PCT}" -v lim='${max_missing_pct}' 'BEGIN { print (ms + 0 > lim + 0) ? 1 : 0 }')"
    LOW_BREADTH=0
    if [ "\${BREADTH_PCT}" != "null" ]; then
      LOW_BREADTH="\$(awk -v br="\${BREADTH_PCT}" -v lim='${max_missing_pct}' 'BEGIN { print (br + 0 < (100.0 - lim)) ? 1 : 0 }')"
    fi

    if [ "\${EXCEEDS_MISSING}" = "1" ] || [ "\${LOW_BREADTH}" = "1" ]; then
      rm -f '${sample_label}.consensus.fasta'
      write_qc_json "FAIL" '${depth_mask_source}' "\${BREADTH_PCT}" "\${MISSING_PCT}" "\${LOWCOV_BP}" "\${VCF_AMBIG_N}" "\${PASS_SNPS}" "Quarantined: callable missingness \${MISSING_PCT}% (limit ${max_missing_pct}%)"
      exit 0
    fi

    if [ '${depth_mask_source}' = "unavailable" ]; then
      write_qc_json "WARN" "unavailable" "null" "\${MISSING_PCT}" "null" "\${VCF_AMBIG_N}" "\${PASS_SNPS}" "depth_mask unavailable (variant-only VCF without lowcov BED or BAM); low-coverage sites could not be masked as N"
    else
      write_qc_json "PASS" '${depth_mask_source}' "\${BREADTH_PCT}" "\${MISSING_PCT}" "\${LOWCOV_BP}" "\${VCF_AMBIG_N}" "\${PASS_SNPS}" "Passed 4-layer mask QC"
    fi
    test -s '${sample_label}.consensus.fasta'
    """

    stub:
    """
    set -euo pipefail
    printf '>%s\\nNNGTACGTACGTACGT\\n' '${sample_label}' > '${sample_label}.consensus.fasta'
    printf '{"sample_label":"%s","qc_status":"PASS","depth_mask_source":"%s","genome_breadth_pct":99.5,"callable_missing_pct":0.5,"lowcov_bp":1,"vcf_ambig_intervals":0,"pass_snps":12,"qc_note":"Stub QC pass"}\\n' '${sample_label}' '${depth_mask_source}' > '${sample_label}.qc.json'
    """
}


process AGGREGATE_QC {
    tag "${analysis_id}"
    container params.plot_image
    cpus 1
    memory '2 GB'
    publishDir path: { "${output_uri}/results" },
        mode: 'copy',
        overwrite: true,
        failOnError: true,
        pattern: 'qc_summary.csv'

    input:
    val output_uri
    val analysis_id
    path qc_jsons, stageAs: 'in_qc/*'
    path result_jsons, stageAs: 'in_json/*'
    val has_result_jsons
    path agg_script

    output:
    path 'qc_summary.csv', emit: qc_summary
    path 'qc_stats.json', emit: qc_stats

    script:
    def res_arg = has_result_jsons ? '--results-dir in_json' : ''
    """
    set -euo pipefail
    python3 '${agg_script}' \\
      --qc-dir in_qc \\
      ${res_arg} \\
      --output-csv qc_summary.csv \\
      --output-json qc_stats.json
    test -s qc_summary.csv
    test -s qc_stats.json
    """

    stub:
    """
    set -euo pipefail
    python3 '${agg_script}' \\
      --qc-dir in_qc \\
      --output-csv qc_summary.csv \\
      --output-json qc_stats.json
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
    path qc_stats
    path masked_ref
    val include_h37rv
    val effective_outgroup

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
    N_PASSING=0
    for fa in cons/*.consensus.fasta; do
      [ -e "\${fa}" ] || continue
      N_PASSING=\$((N_PASSING + 1))
      cat "\${fa}" >> "\${COHORT_TMP}"
    done
    if [ "\${N_PASSING}" -lt 4 ]; then
      echo "ERROR: Only \${N_PASSING} sample(s) passed consensus QC (minimum 4 required). Inspect results/qc_summary.csv for per-sample details." >&2
      exit 1
    fi
    if [ -n '${effective_outgroup}' ] && [ '${effective_outgroup}' != 'H37Rv' ]; then
      if [ ! -s "cons/${effective_outgroup}.consensus.fasta" ]; then
        echo "ERROR: Selected outgroup '${effective_outgroup}' was quarantined by consensus QC; inspect results/qc_summary.csv or omit outgroup." >&2
        exit 1
      fi
    fi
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
      printf '{"fconst":"%s","snp_sites":%s,"passing_samples":%s,"snps_extracted":true}\\n' "\${FCONST_CLEAN}" "\${SNP_SITES}" "\${N_PASSING}" > prep_stats.json
    else
      : > fconst.txt
      printf '{"fconst":null,"snp_sites":%s,"passing_samples":%s,"snps_extracted":true}\\n' "\${SNP_SITES}" "\${N_PASSING}" > prep_stats.json
    fi
    """

    stub:
    """
    set -euo pipefail
    printf '>S1\\nAT\\n>S2\\nAA\\n>S3\\nTT\\n>S4\\nTA\\n' > '${analysis_id}.snps.fasta'
    printf '3,3,3,3' > fconst.txt
    printf '{"fconst":"3,3,3,3","snp_sites":2,"passing_samples":4,"snps_extracted":true}\\n' > prep_stats.json
    """
}


process COMPUTE_SNP_DISTANCES {
    tag "${analysis_id}"
    container params.snp_dists_image
    cpus 2
    memory '8 GB'
    publishDir path: { "${output_uri}/results" },
        mode: 'copy',
        overwrite: true,
        failOnError: true,
        pattern: '*.snp_distances.tsv'

    input:
    val output_uri
    val analysis_id
    path snp_alignment

    output:
    path "${analysis_id}.snp_distances.tsv", emit: distances

    script:
    """
    set -euo pipefail
    snp-dists -b -q '${snp_alignment}' > '${analysis_id}.snp_distances.tsv'
    test -s '${analysis_id}.snp_distances.tsv'
    """

    stub:
    """
    set -euo pipefail
    printf '\\tS1\\tS2\\tS3\\tS4\\n' > '${analysis_id}.snp_distances.tsv'
    printf 'S1\\t0\\t2\\t15\\t18\\n' >> '${analysis_id}.snp_distances.tsv'
    printf 'S2\\t2\\t0\\t16\\t19\\n' >> '${analysis_id}.snp_distances.tsv'
    printf 'S3\\t15\\t16\\t0\\t4\\n' >> '${analysis_id}.snp_distances.tsv'
    printf 'S4\\t18\\t19\\t4\\t0\\n' >> '${analysis_id}.snp_distances.tsv'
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
    path qc_summary_csv

    output:
    path 'results/itol/*.itol.txt', optional: true, emit: itol_annotations
    path 'itol_manifest.txt', emit: manifest

    script:
    def copy_existing = has_existing_itol ? '1' : '0'
    def run_collate = (!has_existing_itol && has_result_jsons) ? '1' : '0'
    """
    set -euo pipefail
    mkdir -p results/itol pass_json
    : > itol_manifest.txt

    python3 - <<'PY' '${qc_summary_csv}' '${copy_existing}' '${run_collate}'
import csv
import glob
import json
import os
import pathlib
import shutil
import sys

qc_path, copy_mode, collate_mode = sys.argv[1], sys.argv[2], sys.argv[3]
passing = set()
with open(qc_path, newline="", encoding="utf-8") as handle:
    for row in csv.DictReader(handle):
        status = (row.get("qc_status") or "").strip().upper()
        sample = (row.get("sample") or "").strip()
        if sample and status != "FAIL":
            passing.add(sample)

def split_itol(line, sep_mode):
    if sep_mode == "TAB":
        return line.split(chr(9))
    if sep_mode == "COMMA":
        return line.split(",")
    if sep_mode == "SPACE":
        return line.split()
    if chr(9) in line:
        return line.split(chr(9))
    if "," in line:
        return line.split(",")
    return line.split()

if copy_mode == "1":
    for src in sorted(glob.glob("in_itol/*.itol.txt")):
        sep_mode = None
        seen_data = False
        header_lines = []
        kept_rows = []
        with open(src, encoding="utf-8", errors="replace") as handle:
            for raw in handle:
                stripped = raw.strip()
                if not seen_data:
                    header_lines.append(raw)
                    upper = stripped.upper()
                    if upper.startswith("SEPARATOR"):
                        tokens = upper.replace(",", " ").replace(chr(9), " ").split()
                        if len(tokens) >= 2 and tokens[1] in ("TAB", "COMMA", "SPACE"):
                            sep_mode = tokens[1]
                    elif stripped == "DATA":
                        seen_data = True
                else:
                    if not stripped or stripped.startswith("#"):
                        kept_rows.append(raw)
                        continue
                    fields = split_itol(raw.rstrip(chr(10) + chr(13)), sep_mode)
                    taxon = fields[0].strip().strip("'\\"") if fields else ""
                    if taxon in passing:
                        kept_rows.append(raw)
        has_taxon = any(line.strip() and not line.strip().startswith("#") for line in kept_rows)
        if seen_data and has_taxon:
            out_path = pathlib.Path("results/itol") / os.path.basename(src)
            out_path.write_text("".join(header_lines + kept_rows), encoding="utf-8")

if collate_mode == "1":
    for src in sorted(glob.glob("in_json/*.results.json")):
        base = os.path.basename(src)
        stem = base[:-len(".results.json")] if base.endswith(".results.json") else os.path.splitext(base)[0]
        matched = stem in passing
        if not matched:
            try:
                payload = json.loads(pathlib.Path(src).read_text(encoding="utf-8", errors="replace"))
                sid = str(payload.get("id") or payload.get("sample_id") or "").strip()
                matched = sid in passing
            except Exception:
                matched = False
        if matched:
            shutil.copyfile(src, os.path.join("pass_json", base))
PY

    if [ "${run_collate}" = "1" ] && ls pass_json/*.results.json >/dev/null 2>&1; then
      TB_TMP="\$(mktemp -d "\${TMPDIR:-/tmp}/tbphy-itol.XXXXXX")"
      trap 'rm -rf "\${TB_TMP}"' EXIT
      if tb-profiler collate --prefix '${analysis_id}' --dir pass_json --format txt --itol --temp "\${TB_TMP}"; then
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
    path qc_stats
    path distance_tsv
    path itol_manifest
    path cluster_script
    path render_script
    path render_html_script
    path summary_script
    path iqtree_summary_helper, stageAs: 'iqtree_build_run_summary.py'

    output:
    path "results/${analysis_id}.tree.svg", emit: tree_svg
    path "results/${analysis_id}.tree.pdf", emit: tree_pdf
    path "results/${analysis_id}.tree.png", emit: tree_png
    path "results/${analysis_id}.tree.html", emit: tree_html
    path "results/${analysis_id}.clusters_per_sample.csv", emit: clusters_per_sample
    path "results/${analysis_id}.cluster_summary.csv", emit: cluster_summary
    path 'results/run.json', emit: run_json

    script:
    """
    set -euo pipefail
    PLOT_TMP="\$(mktemp -d "\${TMPDIR:-/tmp}/tbphy-plot.XXXXXX")"
    trap 'rm -rf "\${PLOT_TMP}"' EXIT
    export MPLCONFIGDIR="\${PLOT_TMP}"
    export HOME="\${PLOT_TMP}"

    mkdir -p results
    python3 '${cluster_script}' \\
      --distance-tsv '${distance_tsv}' \\
      --qc-stats '${qc_stats}' \\
      --out-per-sample 'results/${analysis_id}.clusters_per_sample.csv' \\
      --out-summary 'results/${analysis_id}.cluster_summary.csv' \\
      --out-annotations annotations.json \\
      --out-stats cluster_stats.json

    python3 '${render_script}' \\
      --treefile '${treefile}' \\
      --out-prefix 'results/${analysis_id}.tree' \\
      --title '${analysis_id} (${model})' \\
      --out-meta plot_stats.json \\
      --annotations annotations.json

    SNP_SITES="\$(python3 -c "import json, pathlib; print(json.loads(pathlib.Path('${prep_stats}').read_text()).get('snp_sites') or '')")"
    SNP_ARG=""
    if [ -n "\${SNP_SITES}" ]; then
      SNP_ARG="--snp-sites \${SNP_SITES}"
    fi
    python3 '${render_html_script}' \\
      --treefile '${treefile}' \\
      --annotations annotations.json \\
      --output 'results/${analysis_id}.tree.html' \\
      --title '${analysis_id} (${model})' \\
      --render-helper '${render_script}' \\
      \${SNP_ARG}

    python3 '${summary_script}' \\
      --meta-b64 '${meta_b64}' \\
      --reference-stats '${ref_stats}' \\
      --prep-stats '${prep_stats}' \\
      --plot-stats plot_stats.json \\
      --iqtree-report '${iqtree_report}' \\
      --iqtree-summary-helper '${iqtree_summary_helper}' \\
      --qc-stats '${qc_stats}' \\
      --cluster-stats cluster_stats.json \\
      --itol-manifest '${itol_manifest}' \\
      --output results/run.json

    test -s 'results/${analysis_id}.tree.svg'
    test -s 'results/${analysis_id}.tree.pdf'
    test -s 'results/${analysis_id}.tree.png'
    test -s 'results/${analysis_id}.tree.html'
    test -s 'results/${analysis_id}.cluster_summary.csv'
    test -s 'results/${analysis_id}.clusters_per_sample.csv'
    test -s results/run.json
    """

    stub:
    """
    set -euo pipefail
    mkdir -p results
    python3 '${cluster_script}' \\
      --distance-tsv '${distance_tsv}' \\
      --qc-stats '${qc_stats}' \\
      --out-per-sample 'results/${analysis_id}.clusters_per_sample.csv' \\
      --out-summary 'results/${analysis_id}.cluster_summary.csv' \\
      --out-annotations annotations.json \\
      --out-stats cluster_stats.json
    python3 '${render_html_script}' \\
      --treefile '${treefile}' \\
      --annotations annotations.json \\
      --output 'results/${analysis_id}.tree.html' \\
      --title '${analysis_id} (${model})' \\
      --render-helper '${render_script}'
    printf '<svg/>\\n' > 'results/${analysis_id}.tree.svg'
    printf '%%PDF-1.4\\n' > 'results/${analysis_id}.tree.pdf'
    printf 'PNG\\n' > 'results/${analysis_id}.tree.png'
    printf '{"analysis_id":"%s","pipeline":"tb-phylogeny","version":"0.2.1"}\\n' '${analysis_id}' > results/run.json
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
    def analysisMode = resolve_analysis_mode(params.analysis_mode)
    def maskDrLoci = resolve_bool(params.mask_dr_loci, true, 'mask_dr_loci')
    def minDepth = resolve_min_depth(params.min_depth)
    def maxMissingPct = resolve_max_missing_pct(params.max_missing_pct)
    def minQual = resolve_min_qual(params.min_qual)
    def model = resolve_model(params.model, ALLOWED_MODELS)
    def bootstrapReplicates = resolve_bootstrap(params.bootstrap_replicates)
    def fastModeFlag = resolve_bool(params.fast_mode, false, 'fast_mode')
    def effectiveFastMode = (analysisMode == 'fast') || fastModeFlag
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
    def dummyFile = file("${projectDir}/params.example.json", checkIfExists: true)
    extra_mask_ch = hasExtraMask
        ? file(params.extra_mask_bed_uri.toString().trim(), checkIfExists: true)
        : dummyFile

    prep_ref_script = file("${projectDir}/bin/prepare_reference.py", checkIfExists: true)
    agg_qc_script = file("${projectDir}/bin/aggregate_qc.py", checkIfExists: true)
    cluster_script = file("${projectDir}/bin/cluster_and_annotate.py", checkIfExists: true)
    render_script = file("${projectDir}/../iqtree_phylogeny/bin/render_tree.py", checkIfExists: true)
    render_html_script = file("${projectDir}/bin/render_tree_html.py", checkIfExists: true)
    iqtree_summary_helper = file("${projectDir}/../iqtree_phylogeny/bin/build_run_summary.py", checkIfExists: true)
    summary_script = file("${projectDir}/bin/build_run_summary.py", checkIfExists: true)

    ref = PREPARE_REFERENCE(outputUri, analysisId, maskDrLoci, extra_mask_ch, hasExtraMask, prep_ref_script)

    def bamRecords = records.findAll { it.depth_mask_source == 'bam' }
    def directRecords = records.findAll { it.depth_mask_source != 'bam' }

    bam_ch = Channel.fromList(bamRecords).map { rec ->
        tuple(rec.sample_id, rec.sample_label, rec.vcf_uri, file(rec.bam_uri, checkIfExists: true), minDepth)
    }
    bam_lowcov = COMPUTE_BAM_LOWCOV(bam_ch)

    direct_ch = Channel.fromList(directRecords).map { rec ->
        def lowcovFile = rec.lowcov_uri ? file(rec.lowcov_uri, checkIfExists: true) : dummyFile
        tuple(rec.sample_id, rec.sample_label, file(rec.vcf_uri, checkIfExists: true), lowcovFile, rec.depth_mask_source)
    }
    bam_resolved_ch = bam_lowcov.resolved.map { sid, lbl, vcf_uri, lowcov_bed, src_file ->
        tuple(sid, lbl, file(vcf_uri, checkIfExists: true), lowcov_bed, src_file.text.trim())
    }
    consensus_inputs = direct_ch.mix(bam_resolved_ch)

    cons = BUILD_CONSENSUS(
        consensus_inputs,
        ref.ref_fasta,
        ref.ref_fai,
        ref.shared_mask,
        ref.chrom_name,
        minQual,
        minDepth,
        maxMissingPct,
    )

    def hasJson = !resolved.json_files.isEmpty()
    qc = AGGREGATE_QC(
        outputUri,
        analysisId,
        cons.qc_json.collect(),
        hasJson ? resolved.json_files : [dummyFile],
        hasJson,
        agg_qc_script,
    )

    snps = EXTRACT_SNP_ALIGNMENT(
        outputUri,
        analysisId,
        cons.consensus.ifEmpty(dummyFile).collect(),
        qc.qc_stats,
        ref.masked_ref,
        includeH37Rv,
        effectiveOutgroup,
    )
    dists = COMPUTE_SNP_DISTANCES(outputUri, analysisId, snps.snp_alignment)
    inferred = RUN_IQTREE(
        outputUri,
        analysisId,
        snps.snp_alignment,
        snps.fconst_file,
        model,
        bootstrapReplicates,
        effectiveFastMode,
        effectiveOutgroup,
    )

    def hasItol = !resolved.itol_files.isEmpty()
    itol = COLLECT_ITOL_ANNOTATIONS(
        outputUri,
        analysisId,
        hasItol ? resolved.itol_files : [dummyFile],
        hasItol,
        hasJson ? resolved.json_files : [dummyFile],
        hasJson,
        qc.qc_summary,
    )

    def metaPayload = [
        version: '0.2.1',
        analysis_id: analysisId,
        analysis_mode: analysisMode,
        input_mode: resolved.input_mode,
        mask_dr_loci: maskDrLoci,
        min_depth: minDepth,
        max_missing_pct: maxMissingPct,
        min_qual: minQual,
        model: model,
        bootstrap_replicates: bootstrapReplicates,
        fast_mode: effectiveFastMode,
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
        qc.qc_stats,
        dists.distances,
        itol.manifest,
        cluster_script,
        render_script,
        render_html_script,
        summary_script,
        iqtree_summary_helper,
    )
}
