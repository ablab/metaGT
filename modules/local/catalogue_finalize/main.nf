// Pick one representative per cluster (a metagenome CDS whenever the cluster has one), translate, and write the
// group's catalogue (bin/metagt_catalogue.py finalize).
process CATALOGUE_FINALIZE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.9--1' :
        'biocontainers/python:3.9--1' }"

    input:
    tuple val(meta), path(entries), path(combined), path(clusters), path(cds_table), path(contigs)

    output:
    tuple val(meta), path("${prefix}.catalogue.fna")        , emit: fna
    tuple val(meta), path("${prefix}.catalogue.faa")        , emit: faa
    tuple val(meta), path("${prefix}.catalogue.tsv")        , emit: tsv
    tuple val(meta), path("${prefix}.members.tsv")          , emit: members
    tuple val(meta), path("${prefix}.tx2gene.tsv")          , emit: tx2gene
    tuple val(meta), path("${prefix}.catalogue_summary.tsv"), emit: summary
    tuple val("${task.process}"), val('python'), eval("python --version 2>&1 | sed 's/Python //'"), emit: versions_python, topic: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    metagt_catalogue.py finalize \\
        --entries ${entries} \\
        --combined ${combined} \\
        --clusters ${clusters} \\
        --cds-table ${cds_table} \\
        --contigs ${contigs} \\
        --prefix ${prefix}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.catalogue.fna ${prefix}.catalogue.faa ${prefix}.catalogue.tsv ${prefix}.members.tsv ${prefix}.tx2gene.tsv ${prefix}.catalogue_summary.tsv
    """
}
