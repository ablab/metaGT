//
// Per-group co-assembly (plan D9): all metagenome read pairs of a group -> one metaSPAdes run, all metatranscriptome
// read pairs -> one rnaSPAdes run. metaSPAdes accepts a single paired-end library, so a group's pairs are
// concatenated first (CAT_FASTQ, only when there is more than one pair). Rows whose group provides that assembly
// (meta.assemble == false) are skipped here.
// Provided assemblies (rows with 'assembly') and the SPAdes outputs are normalised the same way by PREPARE_ASSEMBLY
// into one plain FASTA per group and type (+ GFF when provided).
// Also emits the metatranscriptome reads per sample (runs of one sample concatenated) for quantification.
// Group-level channels carry meta = [id: group, group: group, strandedness: the group's strandedness].
//
include { CAT_FASTQ as CAT_FASTQ_METAG    } from '../../../modules/nf-core/cat/fastq/main'
include { CAT_FASTQ as CAT_FASTQ_METAT    } from '../../../modules/nf-core/cat/fastq/main'
include { CAT_FASTQ as CAT_FASTQ_SAMPLE   } from '../../../modules/nf-core/cat/fastq/main'
include { SPADES    as SPADES_METAG       } from '../../../modules/nf-core/spades/main'
include { SPADES    as SPADES_METAT       } from '../../../modules/nf-core/spades/main'
include { PREPARE_ASSEMBLY as PREPARE_METAG } from '../../../modules/local/prepare_assembly'
include { PREPARE_ASSEMBLY as PREPARE_METAT } from '../../../modules/local/prepare_assembly'

workflow ASSEMBLY {
    take:
    ch_samplesheet // channel: [ meta, fastq_1, fastq_2, assembly, gff ] (validated rows)

    main:
    def ch_reads = ch_samplesheet
        .filter { _meta, fq1, _fq2, _asm, _gff -> fq1 }
        .map { meta, fq1, fq2, _asm, _gff -> [meta, [fq1, fq2]] }

    //
    // Group-level read sets for co-assembly, file order fixed by name so -resume and results are stable
    //
    def ch_group_reads = ch_reads
        .filter { meta, _pair -> meta.assemble }
        .map { meta, pair -> [[meta.group, meta.type], meta, pair] }
        .groupTuple()
        .map { key, metas, pairs ->
            def group = key[0]
            def type  = key[1]
            def meta  = [
                id          : group,
                group       : group,
                type        : type,
                single_end  : false,
                strandedness: metas[0].group_strandedness,
                n_pairs     : pairs.size(),
            ]
            [meta, pairs.sort { pair -> pair[0].toString() }.flatten()]
        }
        .branch { meta, _reads ->
            metag_single: meta.type == 'metagenome' && meta.n_pairs == 1
            metag_multi : meta.type == 'metagenome'
            metat_single: meta.n_pairs == 1
            metat_multi : true
        }

    CAT_FASTQ_METAG(ch_group_reads.metag_multi)
    CAT_FASTQ_METAT(ch_group_reads.metat_multi)

    def ch_metag_lib = ch_group_reads.metag_single.mix(CAT_FASTQ_METAG.out.reads)
    def ch_metat_lib = ch_group_reads.metat_single.mix(CAT_FASTQ_METAT.out.reads)

    SPADES_METAG(ch_metag_lib.map { meta, reads -> [meta, reads, [], []] }, [], [])
    SPADES_METAT(ch_metat_lib.map { meta, reads -> [meta, reads, [], []] }, [], [])

    //
    // One assembly per group and type: SPAdes output or the provided assemblies (+ GFFs)
    //
    def groupMeta = { meta -> [id: meta.group, group: meta.group, strandedness: meta.group_strandedness ?: meta.strandedness] }
    def ch_provided = ch_samplesheet
        .filter { _meta, _fq1, _fq2, asm, _gff -> asm }
        .map { meta, _fq1, _fq2, asm, gff -> [[meta.group, meta.type], meta, asm, gff] }
        .groupTuple()
        .map { key, metas, asms, gffs ->
            // order by sample name so contig order and IDs are stable
            def rows = [metas, asms, gffs].transpose().sort { row -> row[0].id }
            [key[1], groupMeta.call(rows[0][0]), rows.collect { row -> row[0].id }, rows.collect { row -> row[1] }, rows.collect { row -> row[2] }.findAll { gff -> gff }]
        }
        .branch { type, _meta, _samples, _asms, _gffs ->
            metag: type == 'metagenome'
            metat: true
        }

    PREPARE_METAG(
        SPADES_METAG.out.scaffolds.map { meta, fa -> [groupMeta.call(meta), [meta.group], [fa], []] }
            .mix(ch_provided.metag.map { _type, meta, samples, asms, gffs -> [meta, samples, asms, gffs] })
    )
    PREPARE_METAT(
        SPADES_METAT.out.transcripts.map { meta, fa -> [groupMeta.call(meta), [meta.group], [fa], []] }
            .mix(ch_provided.metat.map { _type, meta, samples, asms, _gffs -> [meta, samples, asms, []] })
    )

    //
    // Per-sample metatranscriptome reads for quantification (all metaT read rows, also when the
    // group provides its transcriptome)
    //
    def ch_sample_reads = ch_reads
        .filter { meta, _pair -> meta.type == 'metatranscriptome' }
        .map { meta, pair -> [[meta.group, meta.id], meta, pair] }
        .groupTuple()
        .map { _key, metas, pairs ->
            def meta = metas[0].subMap(['id', 'group', 'type', 'strandedness', 'group_strandedness', 'single_end'])
            [meta + [n_pairs: pairs.size()], pairs.sort { pair -> pair[0].toString() }.flatten()]
        }
        .branch { meta, _reads ->
            single: meta.n_pairs == 1
            multi : true
        }
    CAT_FASTQ_SAMPLE(ch_sample_reads.multi)

    emit:
    metag_assembly  = PREPARE_METAG.out.fasta.join(PREPARE_METAG.out.gff, remainder: true)
        .map { meta, fa, gff -> [meta, fa, gff ?: []] }                       // [ meta(group), fasta, gff or [] ]
    metag_contigs   = PREPARE_METAG.out.contigs                               // [ meta(group), contigs.tsv ]
    metat_assembly  = PREPARE_METAT.out.fasta                                 // [ meta(group), fasta ]
    metat_reads     = ch_sample_reads.single.mix(CAT_FASTQ_SAMPLE.out.reads)   // [ meta(sample), [ R1, R2 ] ]
    spades_logs     = SPADES_METAG.out.log.mix(SPADES_METAT.out.log)           // [ meta, log ]
}
