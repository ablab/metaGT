// MMseqs2 easy-linclust (no nf-core module exists; candidate for upstream). Clustering parameters via ext.args.
process MMSEQS_EASYLINCLUST {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/mmseqs2:20.ae60e--he833c27_0' :
        'biocontainers/mmseqs2:20.ae60e--he833c27_0' }"

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("${prefix}_cluster.tsv")  , emit: clusters
    tuple val(meta), path("${prefix}_rep_seq.fasta"), emit: representatives
    tuple val("${task.process}"), val('mmseqs2'), eval("mmseqs version"), emit: versions_mmseqs2, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mmseqs easy-linclust ${fasta} ${prefix} tmp --threads ${task.cpus} ${args}
    rm -rf tmp ${prefix}_all_seqs.fasta
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_cluster.tsv ${prefix}_rep_seq.fasta
    """
}
