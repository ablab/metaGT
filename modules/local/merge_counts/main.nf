// Merge a group's per-sample salmon results into counts.tsv / tpm.tsv (bin/metagt_merge_counts.py).
process MERGE_COUNTS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.9--1' :
        'biocontainers/python:3.9--1' }"

    input:
    tuple val(meta), path(catalogue_tsv), val(samples), path(quant_dirs, stageAs: 'quant/q*/*')

    output:
    tuple val(meta), path("${prefix}.counts.tsv")       , emit: counts
    tuple val(meta), path("${prefix}.tpm.tsv")          , emit: tpm
    tuple val(meta), path("${prefix}.quant_summary.tsv"), emit: summary
    tuple val("${task.process}"), val('python'), eval("python --version 2>&1 | sed 's/Python //'"), emit: versions_python, topic: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def dirs  = quant_dirs instanceof List ? quant_dirs : [quant_dirs]
    def pairs = [samples, dirs].transpose().collect { sample_dir -> "${sample_dir[0]}=${sample_dir[1]}" }
    """
    metagt_merge_counts.py --catalogue ${catalogue_tsv} --prefix ${prefix} ${pairs.join(' ')}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.counts.tsv ${prefix}.tpm.tsv ${prefix}.quant_summary.tsv
    """
}
