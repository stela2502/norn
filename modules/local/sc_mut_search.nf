process SC_MUT_SEARCH {
    publishDir { "${params.outdir}/mutations" }, mode: 'copy'

    input:
    tuple val(ids), path(bams, stageAs: 'samples??/*')
    path genome

    output:
    path 'targets.vcf', emit: vcf
    path 'discovery-samples.txt', emit: selected_samples

    script:
    def paths = bams instanceof Collection ? bams : [bams]
    def links = ids.withIndex().collect { id, i -> "ln -s '${paths[i]}' '${id}.bam'" }.join('\n')
    def inputs = ids.collect { "'${it}.bam'" }.join(' ')
    """
    printf '%s\\n' ${ids.collect { "'${it}'" }.join(' ')} > discovery-samples.txt
    ${links}
    for bam in ${inputs}; do samtools quickcheck "\$bam"; done
    sc-mut-search discover --bam ${inputs} --reference '${genome}' \\
        --substitutions '${params.mutation_substitutions}' \\
        ${params.mutation_options ?: ''} --out targets.vcf
    test -s targets.vcf
    """

    stub:
    """
    printf '%s\\n' ${ids.collect { "'${it}'" }.join(' ')} > discovery-samples.txt
    printf '##fileformat=VCFv4.2\\n#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\n' > targets.vcf
    """
}
