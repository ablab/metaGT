// Normalise a group's assembly (SPAdes output or provided assemblies/MAGs) into one plain FASTA, plus the GFF when
// one is provided: concatenation, contig-ID prefixing on collision, seqid and emptiness checks
// (bin/metagt_prepare_assembly.py).
process PREPARE_ASSEMBLY {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.9--1' :
        'biocontainers/python:3.9--1' }"

    input:
    tuple val(meta), val(samples), path(fastas, stageAs: 'in/fasta*/*'), path(gffs, stageAs: 'in/gff*/*')

    output:
    tuple val(meta), path("${prefix}.fa")         , emit: fasta
    tuple val(meta), path("${prefix}.gff")        , emit: gff, optional: true
    tuple val(meta), path("${prefix}.contigs.tsv"), emit: contigs
    tuple val(meta), stdout, emit: warnings
    tuple val("${task.process}"), val('python'), eval("python --version 2>&1 | sed 's/Python //'"), emit: versions_python, topic: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def fasta_list = fastas instanceof List ? fastas : [fastas]
    def gff_list   = gffs instanceof List ? gffs : (gffs ? [gffs] : [])
    def manifest   = [samples, fasta_list].transpose().withIndex().collect { entry, i ->
        "${entry[0]}\t${entry[1]}\t${gff_list ? gff_list[i] : '-'}"
    }
    """
    cat <<'MANIFEST' > manifest.tsv
    ${manifest.join('\n    ')}
    MANIFEST

    metagt_prepare_assembly.py --manifest manifest.tsv --prefix ${prefix}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    def stub_gff = (gffs instanceof List ? gffs : (gffs ? [gffs] : [])) ? "touch ${prefix}.gff" : ''
    """
    touch ${prefix}.fa ${prefix}.contigs.tsv
    ${stub_gff}
    """
}
