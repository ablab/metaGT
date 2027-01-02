// Transcript extraction = "correction" (plan D13, 1d; bin/metagt_extract.py): select the metagenome CDS covered by
// transcripts, write them in coding orientation, and collect the transcript segments absent from the metagenome
// for ORF calling. Parameters come from ext.args (conf/modules.config).
process EXTRACT_TRANSCRIPTS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pysam:0.24.1--py312hf5ad864_0' :
        'biocontainers/pysam:0.24.1--py312hf5ad864_0' }"

    input:
    tuple val(meta), path(bam), path(bai), path(contigs), path(gff), path(transcripts)

    output:
    tuple val(meta), path("${prefix}.cds.fna")        , emit: cds
    tuple val(meta), path("${prefix}.cds.tsv")        , emit: cds_table
    tuple val(meta), path("${prefix}.orf_input.fa")   , emit: orf_input
    tuple val(meta), path("${prefix}.transcripts.tsv"), emit: transcript_table
    tuple val(meta), path("${prefix}.edge.tsv")       , emit: edge
    tuple val(meta), path("${prefix}.summary.tsv")    , emit: summary
    tuple val("${task.process}"), val('pysam'), eval("python -c 'import pysam; print(pysam.__version__)'"), emit: versions_pysam, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    metagt_extract.py \\
        --bam ${bam} \\
        --contigs ${contigs} \\
        --gff ${gff} \\
        --transcripts ${transcripts} \\
        --strandedness ${meta.strandedness ?: 'unstranded'} \\
        --prefix ${prefix} \\
        ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.cds.fna ${prefix}.cds.tsv ${prefix}.transcripts.tsv ${prefix}.edge.tsv ${prefix}.summary.tsv
    printf '>stub\nATG\n' > ${prefix}.orf_input.fa  # non-empty, so a stub run reaches ORF calling
    """
}
