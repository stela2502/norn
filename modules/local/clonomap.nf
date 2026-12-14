process CLONOMAP {
    tag { "${meta.id}" }
    // Publish the complete directory once, under its public name.
    // Individual channel outputs remain available to downstream tasks.
    publishDir { "${params.outdir}/${meta.id}" }, mode: params.publish_mode,
        saveAs: { name -> name == 'clonomap_out' ? 'clonomap' : null }

    input:
    tuple val(meta), path(vdj_calls), path(vdj_receptors), path(airr), path(mapping_info)
    path model_vault_files

    output:
    tuple val(meta), path('clonomap_out/cells.tsv'), emit: cells
    tuple val(meta), path('clonomap_out'), emit: results

    script:
    def plots_arg = params.clonomap_plots ? '' : '--no-plots'
    def vault_arg = model_vault_files ? '--vault ' + model_vault_files[0].toString() : ''
    """

    clonomap --vdj-out . --out clonomap_out ${vault_arg} ${plots_arg} ${params.clonomap_extra_args ?: ''}
    """

    stub:
    """
    mkdir -p clonomap_out
    printf 'source\tcell\tfamily\tlc_clone\n' > clonomap_out/cells.tsv
    touch clonomap_out/families.tsv clonomap_out/reference_candidates.tsv clonomap_out/hc_unassigned.tsv
    """
}
