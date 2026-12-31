// Reference for strandedness detection (bin/metagt_strandedness.py): the group's metagenome CDS in sense
// orientation, longest contigs first, capped (ext.args --max-bp).
process STRANDEDNESS_REFERENCE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.9--1' :
        'biocontainers/python:3.9--1' }"

    input:
    tuple val(meta), path(contigs), path(gff)

    output:
    tuple val(meta), path("${prefix}.fna"), emit: fasta
    tuple val("${task.process}"), val('python'), eval("python --version 2>&1 | sed 's/Python //'"), emit: versions_python, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}.strandedness_reference"
    """
    metagt_strandedness.py --contigs ${contigs} --gff ${gff} --prefix ${prefix} ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.strandedness_reference"
    """
    printf '>stub\\nATG\\n' > ${prefix}.fna
    """
}
