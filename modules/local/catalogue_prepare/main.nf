// Combine a group's selected metagenome CDS and transcript ORFs for clustering; apply the contig-edge rule
// (bin/metagt_catalogue.py prepare).
process CATALOGUE_PREPARE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.9--1' :
        'biocontainers/python:3.9--1' }"

    input:
    tuple val(meta), path(cds), path(edge), path(orf_cds), path(orf_pep)

    output:
    tuple val(meta), path("${prefix}.combined.fna"), emit: fasta
    tuple val(meta), path("${prefix}.entries.tsv") , emit: entries
    tuple val("${task.process}"), val('python'), eval("python --version 2>&1 | sed 's/Python //'"), emit: versions_python, topic: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def orfs = orf_cds ? "--orf-cds ${orf_cds} --orf-pep ${orf_pep}" : ''
    """
    metagt_catalogue.py prepare --cds ${cds} --edge ${edge} ${orfs} --prefix ${prefix}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.entries.tsv
    printf '>stub\nATG\n' > ${prefix}.combined.fna  # non-empty, so a stub run reaches clustering and quantification
    """
}
