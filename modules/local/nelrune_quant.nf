def arg(flag, value) {
    value != null && value.toString() != '' ? "${flag} ${value}" : ''
}

def boolArg(flag, value) {
    value as boolean ? flag : ''
}

def listArg(flag, value) {
    if (value == null || value.toString().trim() == '') return ''
    def vals = value instanceof Collection ? value : value.toString().split(',').collect { it.trim() }.findAll { it }
    vals ? "${flag} ${vals.join(' ')}" : ''
}

process NELRUNE_QUANT {
    tag { "${meta.id}" }
    debug { params.health_server as boolean }
    // Publish the complete directory once, under its public name.
    // Individual channel outputs remain available to downstream tasks.
    publishDir { "${params.outdir}/${meta.id}" }, mode: params.publish_mode,
        saveAs: { name -> name == 'nelrune_out' ? 'nelrune' : null }

    input:
    tuple val(meta), path(bam), path(prepare_dir)
    path splice_index
    path genome
    path vcf

    output:
    tuple val(meta), path('nelrune_out'), emit: full_results
    tuple val(meta), path('nelrune_out/filtered/exprs'), emit: filtered_exprs
    tuple val(meta), path('nelrune_out/filtered/exonic_exprs'), emit: filtered_exonic_exprs
    tuple val(meta), path('nelrune_out/filtered/intronic_exprs'), emit: filtered_intronic_exprs
    tuple val(meta), path('nelrune_out/raw/exprs'), emit: raw_exprs
    tuple val(meta), path('nelrune_out/raw/exonic_exprs'), emit: raw_exonic_exprs
    tuple val(meta), path('nelrune_out/raw/intronic_exprs'), emit: raw_intronic_exprs
    tuple val(meta), path('nelrune_out/nelrune-report.txt'), emit: qc
    tuple val(meta), path('nelrune_out/quantlog.jaml'), path('nelrune_out/quant.log.html'), emit: run_log

    script:

    def preparationArg = "--prepare ${prepare_dir} --chemistry ${meta.chemistry}"
    def primerStructureArg = arg('--primer-structure', params.primer_structure)
    def whitelistArg = arg('--whitelist', params.whitelist)
    // The genome FASTA is a SNP-only runtime dependency. Norn still stages it
    // through a path input so that, when SNP collection is requested, the
    // container sees the same reference that Norn used to build its indexes.
    def collectSnps = vcf && !vcf.isEmpty()
    def genomeArg = collectSnps ? "--genome ${genome}" : ''
    def vcfArg = collectSnps ? "--vcf ${vcf}" : ''
    def maxReadsArg = arg('--max-reads', params.max_reads)
    def readTagArg = listArg('--read-tag-table', params.read_tag_table)
    def bamOutArg = arg('--bam-out', params.bam_out)
    def minUmiCountArg = arg('--min-umi-count', params.min_umi_counts)
    def healthPort = (params.nelrune_health_port_base as int) + (task.index as int) - 1
    def healthArg = params.health_server ? "--health-port ${healthPort} --health-hostname \"\$health_host\"" : '--no-health-server'

    """
    mkdir -p lumrik_tmp
    export LUMRIK_TMPDIR="\$PWD/lumrik_tmp"
    health_host="\$(hostname -s 2>/dev/null || hostname)"

    nelrune quant \\
        --bam ${bam} \\
        ${preparationArg} \\
        ${primerStructureArg} \\
        ${whitelistArg} \\
        --whitelist-mismatches ${params.whitelist_mismatches} \\
        ${boolArg('--detect-reverse-complement', params.detect_reverse_complement)} \\
        --index ${splice_index} \\
        ${genomeArg} \\
        ${vcfArg} \\
        --quant-mode ${params.quant_mode} \\
        --min-mapq ${params.min_mapq} \\
        --threads ${params.nelrune_quant_threads} \\
        ${maxReadsArg} \\
        ${boolArg('--read1-only', params.read1_only)} \\
        ${boolArg('--no-genome-refine', params.no_genome_refine)} \\
        ${boolArg('--require-strand', params.require_strand)} \\
        ${boolArg('--require-exact-junction-chain', params.require_exact_junction_chain)} \\
        --max-5p-overhang-bp ${params.max_5p_overhang_bp} \\
        --max-3p-overhang-bp ${params.max_3p_overhang_bp} \\
        --allowed-intronic-gap-size ${params.allowed_intronic_gap_size} \\
        --snp-min-anchor ${params.snp_min_anchor} \\
        ${readTagArg} \\
        --rt-read-id-column ${params.rt_read_id_column} \\
        --rt-cell-column ${params.rt_cell_column} \\
        --rt-cell-qual-column ${params.rt_cell_qual_column} \\
        --rt-umi-column ${params.rt_umi_column} \\
        --rt-umi-qual-column ${params.rt_umi_qual_column} \\
        --rt-original-read-id-column ${params.rt_original_read_id_column} \\
        --analysis-type ${params.analysis_type} \\
        --cell-tag ${params.cell_tag} \\
        --umi-tag ${params.umi_tag} \\
        ${bamOutArg} \\
        ${minUmiCountArg} \\
        --outpath nelrune_out \\
        ${healthArg} \\
        ${params.nelrune_quant_extra_args ?: ''} \\
        >nelrune-quant.console.log 2>&1 &
    lumrik_pid=\$!

    if ${params.health_server}; then
        health_ready=0
        for _ in \$(seq 1 150); do
            if ! kill -0 "\$lumrik_pid" 2>/dev/null; then break; fi
            if (echo > /dev/tcp/127.0.0.1/${healthPort}) >/dev/null 2>&1; then
                printf '\nNorn health server\n  NELRUNE_QUANT (%s)  http://%s:%s\n\n' '${meta.id}' "\$health_host" '${healthPort}'
                health_ready=1
                break
            fi
            sleep 0.2
        done
        if [[ "\$health_ready" -eq 0 ]] && kill -0 "\$lumrik_pid" 2>/dev/null; then
            printf '\nNorn health server\n  NELRUNE_QUANT (%s)  starting on http://%s:%s\n\n' '${meta.id}' "\$health_host" '${healthPort}'
        fi
    fi

    set +e
    wait "\$lumrik_pid"
    lumrik_status=\$?
    set -e
    if [[ "\$lumrik_status" -ne 0 ]]; then
        tail -n 80 nelrune-quant.console.log >&2 || true
        exit "\$lumrik_status"
    fi
    """

    stub:
    """
    for layer in exprs exonic_exprs intronic_exprs; do
        mkdir -p nelrune_out/filtered/\$layer nelrune_out/raw/\$layer
        touch nelrune_out/filtered/\$layer/matrix.mtx.gz nelrune_out/filtered/\$layer/features.tsv.gz nelrune_out/filtered/\$layer/barcodes.tsv.gz
        touch nelrune_out/raw/\$layer/matrix.mtx.gz nelrune_out/raw/\$layer/features.tsv.gz nelrune_out/raw/\$layer/barcodes.tsv.gz
    done
    touch nelrune_out/nelrune-report.txt nelrune_out/quantlog.jaml nelrune_out/quant.log.html
    """
}
