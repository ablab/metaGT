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
// Gene calling (pyrodigal, unless the metagenome assemblies come with a GFF) runs here because strandedness
// detection needs the genes: 'auto' metatranscriptome samples of a group that assembles its metatranscriptome are
// mapped (first 1M pairs, salmon -l A) to the group's metagenome CDS in sense orientation, the share of pairs on the
// sense strand decides forward / reverse / unstranded (strandednessFromSalmon), and the group's rnaSPAdes run waits
// for the result. The resolved strandedness replaces 'auto' in every emitted meta, so all later steps follow it.
//
include { CAT_FASTQ as CAT_FASTQ_METAG    } from '../../../modules/nf-core/cat/fastq/main'
include { CAT_FASTQ as CAT_FASTQ_METAT    } from '../../../modules/nf-core/cat/fastq/main'
include { CAT_FASTQ as CAT_FASTQ_SAMPLE   } from '../../../modules/nf-core/cat/fastq/main'
include { SPADES    as SPADES_METAG       } from '../../../modules/nf-core/spades/main'
include { SPADES    as SPADES_METAT       } from '../../../modules/nf-core/spades/main'
include { PREPARE_ASSEMBLY as PREPARE_METAG } from '../../../modules/local/prepare_assembly'
include { PREPARE_ASSEMBLY as PREPARE_METAT } from '../../../modules/local/prepare_assembly'
include { PYRODIGAL                       } from '../../../modules/nf-core/pyrodigal/main'
include { STRANDEDNESS_REFERENCE          } from '../../../modules/local/strandedness_reference'
include { SALMON_INDEX as SALMON_INDEX_STRANDEDNESS } from '../../../modules/nf-core/salmon/index/main'
include { STRANDEDNESS_DETECT             } from '../../../modules/local/strandedness_detect'
include { strandednessFromSalmon          } from '../utils_nfcore_metagt_pipeline'
include { readLibFormatCounts             } from '../utils_nfcore_metagt_pipeline'

workflow ASSEMBLY {
    take:
    ch_samplesheet       // channel: [ meta, fastq_1, fastq_2, assembly, gff ] (validated rows)
    stranded_threshold   // value: strand share for forward/reverse
    unstranded_threshold // value: largest sense/antisense difference for unstranded
    outdir               // value: for strandedness/strandedness.tsv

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
    PREPARE_METAG.out.warnings.subscribe { meta, messages ->
        messages.readLines().each { message -> log.warn("Group '${meta.id}': ${message}") }
    }

    //
    // Gene calling on metagenome assemblies without a provided GFF (pyrodigal -p meta, plan D3)
    //
    def ch_metag_assembly = PREPARE_METAG.out.fasta.join(PREPARE_METAG.out.gff, remainder: true)
        .map { meta, fa, gff -> [meta, fa, gff ?: []] }
    def ch_metag = ch_metag_assembly.branch { _meta, _fa, gff ->
        provided: gff
        predict : true
    }
    PYRODIGAL(ch_metag.predict.map { meta, fa, _gff -> [meta, fa] }, 'gff')
    def ch_genes = ch_metag.provided.map { meta, _fa, gff -> [meta, gff] }.mix(PYRODIGAL.out.annotations)

    //
    // Strandedness detection for 'auto' samples of groups that assemble their metatranscriptome: the first run of
    // each sample against the group's sense-oriented metagenome CDS
    //
    def ch_detect_reads = ch_reads
        .filter { meta, _pair -> meta.detect_strandedness }
        .map { meta, pair -> [[meta.group, meta.id], meta, pair] }
        .groupTuple()
        .map { _key, metas, pairs ->
            [metas[0].subMap(['id', 'group', 'type', 'group_metat_samples']), pairs.sort { pair -> pair[0].toString() }[0]]
        }
    STRANDEDNESS_REFERENCE(
        ch_detect_reads.map { meta, _pair -> [meta.group, true] }.unique()
            .join(PREPARE_METAG.out.fasta.map { meta, fa -> [meta.id, meta, fa] }, failOnMismatch: false)
            .join(ch_genes.map { meta, gff -> [meta.id, gff] }, failOnMismatch: false)
            .map { _group, _flag, meta, fa, gff -> [meta, fa, gff] }
    )
    SALMON_INDEX_STRANDEDNESS(STRANDEDNESS_REFERENCE.out.fasta.map { meta, fa -> [meta, fa, []] })
    STRANDEDNESS_DETECT(
        ch_detect_reads.map { meta, pair -> [meta.group, meta, pair] }
            .combine(SALMON_INDEX_STRANDEDNESS.out.index.map { meta, index -> [meta.id, index] }, by: 0)
            .map { _group, meta, pair, index -> [meta, pair, index] }
    )
    def ch_detected = STRANDEDNESS_DETECT.out.lib_format_counts.map { meta, json ->
        def res = strandednessFromSalmon(readLibFormatCounts(json), stranded_threshold as double, unstranded_threshold as double)
        def pct = res.sense_pct == null ? 'NA' : String.format('%.1f%%', res.sense_pct)
        if (res.determined) {
            log.info("Sample '${meta.id}' (group '${meta.group}'): strandedness detected as ${res.strandedness} (${pct} of ${res.pairs} pairs on the sense strand of metagenome CDS)")
        } else {
            log.warn("Sample '${meta.id}' (group '${meta.group}'): strandedness undetermined (${pct} of ${res.pairs} pairs on the sense strand of metagenome CDS); processing it as unstranded. Set its strandedness in the samplesheet if you know it.")
        }
        [meta, res]
    }

    //
    // One strandedness per group: declared for groups without detection; for the others resolved from all their
    // metaT samples (declared or detected) once every detection is done; disagreeing samples -> unstranded
    //
    def ch_group_fixed = ch_samplesheet
        .map { row -> row[0] }
        .filter { meta -> !meta.group_detect }
        .map { meta -> [meta.group, meta.group_strandedness] }
        .unique()
    def ch_group_resolved = ch_reads
        .filter { meta, _pair -> meta.group_detect && meta.type == 'metatranscriptome' && !meta.detect_strandedness }
        .map { meta, _pair -> [meta.group, meta.id, meta.strandedness, meta.group_metat_samples] }
        .unique()
        .mix(ch_detected.map { meta, res -> [meta.group, meta.id, res.strandedness, meta.group_metat_samples] })
        .map { group, sample, strand, n -> [groupKey(group, n), sample, strand] }
        .groupTuple()
        .map { group, _samples, strands ->
            def unique = strands.unique()
            if (unique.size() > 1) {
                log.warn("Group '${group}': metatranscriptome samples disagree on strandedness (${unique.sort().join(', ')}); assembling as unstranded")
            }
            [group.toString(), unique.size() == 1 ? unique[0] : 'unstranded']
        }
    def ch_group_strand = ch_group_fixed.mix(ch_group_resolved)
    // replace a group-level meta's strandedness with the group's resolved one
    def resolveGroup = { ch ->
        ch.map { row -> [row[0].group, row] }
            .join(ch_group_strand, failOnMismatch: false)
            .map { _group, row, strand -> [row[0] + [strandedness: strand]] + row.drop(1) }
    }

    SPADES_METAT(resolveGroup.call(ch_metat_lib).map { meta, reads -> [meta, reads, [], []] }, [], [])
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
            def meta = metas[0].subMap(['id', 'group', 'type', 'strandedness', 'detect_strandedness', 'single_end'])
            [meta + [n_pairs: pairs.size()], pairs.sort { pair -> pair[0].toString() }.flatten()]
        }
        .branch { meta, _reads ->
            single: meta.n_pairs == 1
            multi : true
        }
    CAT_FASTQ_SAMPLE(ch_sample_reads.multi)
    // detected samples are quantified with their detected strandedness
    def ch_metat_reads = ch_sample_reads.single.mix(CAT_FASTQ_SAMPLE.out.reads).branch { meta, _reads ->
        detected: meta.detect_strandedness
        declared: true
    }
    def ch_metat_reads_resolved = ch_metat_reads.declared.mix(
        ch_metat_reads.detected.map { meta, reads -> [[meta.group, meta.id], meta, reads] }
            .join(ch_detected.map { meta, res -> [[meta.group, meta.id], res.strandedness] }, failOnMismatch: true)
            .map { _key, meta, reads, strand -> [meta + [strandedness: strand], reads] }
    )

    //
    // Detected strandedness per sample: strandedness/strandedness.tsv and a MultiQC table
    //
    def strand_cols = ['pairs_on_metagenome_cds', 'sense_pct', 'strandedness', 'determined']
    def ch_strand_rows = ch_detected.map { meta, res ->
        [meta.group, meta.id, res.pairs, res.sense_pct == null ? 'NA' : String.format('%.1f', res.sense_pct),
         res.strandedness, res.determined ? 'yes' : 'no']
    }
    // copied rather than collectFile(storeDir:), which creates the folder even when no sample is detected
    ch_strand_rows.map { row -> row.join('\t') }
        .collectFile(name: 'strandedness.tsv', newLine: true, sort: true, seed: (['group', 'sample'] + strand_cols).join('\t'))
        .subscribe { tsv -> tsv.copyTo(file("${outdir}/strandedness/strandedness.tsv")) }
    def stranded_pct   = String.format('%.0f', 100 * (stranded_threshold as double))
    def unstranded_pts = String.format('%.0f', 100 * (unstranded_threshold as double))
    def ch_strand_mqc = ch_strand_rows.map { row -> (["${row[0]}_${row[1]}"] + row.drop(2)).join('\t') }
        .collectFile(name: 'metagt_strandedness_mqc.tsv', newLine: true, sort: true, seed: [
            "# id: 'metagt_strandedness'",
            "# section_name: 'metaGT strandedness'",
            "# description: 'Samples with strandedness auto (group_sample): read pairs of the first 1M that map to the group metagenome CDS, the share on the sense strand, and the strandedness used: forward or reverse when at least ${stranded_pct}% of pairs are on one strand, unstranded when the two shares are within ${unstranded_pts} points, otherwise undetermined and processed as unstranded.'",
            "# plot_type: 'table'",
            (['sample'] + strand_cols).join('\t'),
        ].join('\n'))

    emit:
    metag_assembly  = resolveGroup.call(ch_metag_assembly)                          // [ meta(group), fasta, gff or [] ]
    metag_contigs   = resolveGroup.call(PREPARE_METAG.out.contigs)                  // [ meta(group), contigs.tsv ]
    genes           = resolveGroup.call(ch_genes)                                   // [ meta(group), gff ]
    metat_assembly  = PREPARE_METAT.out.fasta                                  // [ meta(group), fasta ]
    metat_reads     = ch_metat_reads_resolved                                  // [ meta(sample), [ R1, R2 ] ]
    spades_logs     = SPADES_METAG.out.log.mix(SPADES_METAT.out.log)           // [ meta, log ]
    strandedness_mqc = ch_strand_mqc                                           // path: MultiQC table
}
