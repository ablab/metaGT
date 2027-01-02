// Strandedness detection for one metatranscriptome sample: salmon maps the first ext.pairs read pairs [1,000,000]
// to the group's sense-oriented metagenome CDS (STRANDEDNESS_REFERENCE + salmon index) with -l A and --skipQuant,
// and reports the orientations in lib_format_counts.json (ISF = read 1 on the sense strand, ISR = antisense).
// The decision is made from that file in the pipeline (strandednessFromSalmon). Same container as SALMON_QUANT.
process STRANDEDNESS_DETECT {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/f3/f3f26f40dd50f421afb6797d09e75aac5baaa7aa715f2d4190e865168b0a6163/data'
        : 'community.wave.seqera.io/library/salmon:2.11.0--989e01c80144b039'}"

    input:
    tuple val(meta), path(reads), path(index)

    output:
    tuple val(meta), path("${prefix}.lib_format_counts.json"), emit: lib_format_counts
    tuple val("${task.process}"), val('salmon'), eval('salmon --version | sed -e "s/salmon //g"'), topic: versions, emit: versions_salmon

    script:
    def args  = task.ext.args ?: ''
    def lines = 4L * (task.ext.pairs ?: 1000000)
    prefix = task.ext.prefix ?: "${meta.id}"
    // The first pairs of the first run are enough to see the orientation; head stops reading the files early.
    // salmon exits with an error when no fragment maps, after writing lib_format_counts.json: that is a valid result
    // (too few pairs -> undetermined), so only a missing file fails the task.
    """
    salmon quant \\
        --index ${index} \\
        -l A \\
        -1 <(gzip -cdf ${reads[0]} | head -n ${lines}) \\
        -2 <(gzip -cdf ${reads[1]} | head -n ${lines}) \\
        --skipQuant \\
        --threads ${task.cpus} \\
        ${args} \\
        -o salmon_out \\
        || [ -s salmon_out/lib_format_counts.json ]

    cp salmon_out/lib_format_counts.json ${prefix}.lib_format_counts.json
    rm -f salmon_out/intermediate_mappings.rad
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.lib_format_counts.json
    """
}
