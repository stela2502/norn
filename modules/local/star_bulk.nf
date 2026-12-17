process STAR_BULK {
    tag { meta.id }
    publishDir { "${params.outdir}/${meta.id}/star" }, mode: 'copy'

    input:
    tuple val(meta), path(r1, stageAs: 'r1/*'), path(r2, stageAs: 'r2/*')
    path mapper_index

    output:
    tuple val(meta), path('nelrune.mapper.bam'), emit: bam
    tuple val(meta), path('Log.final.out'), path('Log.out'), path('Log.progress.out'), emit: qc

    script:
    def reads = [r1, r2].findAll { it }.collect { files ->
        (files instanceof Collection ? files : [files]).join(',')
    }.collect { "'${it}'" }.join(' ')
    def starBin = params.mapper_bin ?: 'STAR'
    """
    ${starBin} --runThreadN ${task.cpus} --genomeDir '${mapper_index}' \\
        --readFilesIn ${reads} --readFilesCommand zcat \\
        --outSAMtype BAM Unsorted --outSAMattributes NH HI AS nM NM MD \\
        --outSAMunmapped Within --outFileNamePrefix star. \\
        ${params.mapper_options ?: ''}
    samtools collate -@ ${task.cpus} -o nelrune.mapper.bam star.Aligned.out.bam
    samtools quickcheck nelrune.mapper.bam
    mv star.Log.final.out Log.final.out
    mv star.Log.out Log.out
    mv star.Log.progress.out Log.progress.out
    """

    stub:
    """
    touch nelrune.mapper.bam Log.final.out Log.out Log.progress.out
    """
}
