/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { FASTQC                 } from '../modules/nf-core/fastqc/main'
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { ASSEMBLY               } from '../subworkflows/local/assembly'
include { MINIMAP2_ALIGN         } from '../modules/nf-core/minimap2/align/main'
include { EXTRACT_TRANSCRIPTS    } from '../modules/local/extract_transcripts'
include { TRANSDECODER_LONGORF   } from '../modules/nf-core/transdecoder/longorf/main'
include { TRANSDECODER_PREDICT   } from '../modules/nf-core/transdecoder/predict/main'
include { CATALOGUE_PREPARE      } from '../modules/local/catalogue_prepare'
include { MMSEQS_EASYLINCLUST    } from '../modules/local/mmseqs_easylinclust'
include { CATALOGUE_FINALIZE     } from '../modules/local/catalogue_finalize'
include { SALMON_INDEX           } from '../modules/nf-core/salmon/index/main'
include { SALMON_QUANT           } from '../modules/nf-core/salmon/quant/main'
include { MERGE_COUNTS           } from '../modules/local/merge_counts'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_metagt_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow METAGT {

    take:
    ch_samplesheet // channel: samplesheet read in from --input
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir
    stranded_threshold   // strandedness detection: strand share for forward/reverse
    unstranded_threshold // strandedness detection: largest sense/antisense difference for unstranded

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()
    //
    // MODULE: Run FastQC on every read pair (one row = one pair)
    //
    def ch_reads = ch_samplesheet
        .filter { _meta, fq1, _fq2, _asm, _gff -> fq1 }
        .map { meta, fq1, fq2, _asm, _gff -> [meta.group, meta.type, meta.id, meta, [fq1, fq2]] }
        .groupTuple(by: [0, 1, 2])
        .flatMap { _group, _type, _id, metas, pairs ->
            // runs of one sample get a stable index (sorted by file name)
            def sorted = [metas, pairs].transpose().sort { m_p -> m_p[1][0].toString() }
            sorted.withIndex().collect { m_p, i ->
                def meta = m_p[0]
                def tag  = meta.type == 'metagenome' ? 'metaG' : 'metaT'
                [meta + [id: "${meta.group}_${tag}_${meta.id}" + (sorted.size() > 1 ? "_run${i + 1}" : '')], m_p[1]]
            }
        }
    FASTQC(ch_reads)

    //
    // SUBWORKFLOW: per-group co-assembly (metaSPAdes, rnaSPAdes), gene calling on the metagenome (pyrodigal unless
    // a GFF is provided), strandedness detection for 'auto' samples, and per-sample metaT reads
    //
    ASSEMBLY(ch_samplesheet, stranded_threshold, unstranded_threshold, outdir)
    def ch_genes = ASSEMBLY.out.genes

    //
    // MODULE: align each group's transcripts to its metagenome contigs (sorted + indexed BAM)
    //
    def ch_align_in = ASSEMBLY.out.metat_assembly
        .join(ASSEMBLY.out.metag_assembly.map { meta, fa, _gff -> [meta, fa] }, failOnMismatch: true, failOnDuplicate: true)
        .multiMap { meta, transcripts, contigs ->
            transcripts: [meta, transcripts]
            contigs    : [meta, contigs]
        }
    MINIMAP2_ALIGN(ch_align_in.transcripts, ch_align_in.contigs, true, 'bai', false, false)

    //
    // MODULE: transcript extraction = correction (select covered CDS, collect metaG-absent segments for ORF calling)
    //
    EXTRACT_TRANSCRIPTS(
        MINIMAP2_ALIGN.out.bam
            .join(MINIMAP2_ALIGN.out.index, failOnMismatch: true)
            .join(ASSEMBLY.out.metag_assembly.map { meta, fa, _gff -> [meta, fa] }, failOnMismatch: true)
            .join(ch_genes, failOnMismatch: true)
            .join(ASSEMBLY.out.metat_assembly, failOnMismatch: true)
    )

    //
    // MODULES: ORF calling on transcript segments absent from the metagenome (TransDecoder).
    // Groups without such segments skip it.
    //
    def ch_orf_input = EXTRACT_TRANSCRIPTS.out.orf_input.filter { _meta, fa -> fa.size() > 0 }
    TRANSDECODER_LONGORF(ch_orf_input)
    // LongOrfs can succeed with an empty CDS file. Predict cannot train on zero candidates.
    // The catalogue's outer join below keeps these groups, just like groups with no ORF input.
    // Stub runs intentionally use empty files to exercise the full workflow.
    def ch_predict_in = ch_orf_input
        .join(TRANSDECODER_LONGORF.out.cds, failOnMismatch: true)
        .filter { _meta, _fa, cds -> workflow.stubRun || cds.size() > 0 }
        .multiMap { meta, fa, cds ->
            fasta : [meta, fa]
            folder: cds.parent
        }
    TRANSDECODER_PREDICT(ch_predict_in.fasta, ch_predict_in.folder)

    //
    // MODULES: catalogue per group = selected metaG CDS + transcript ORFs, clustered (MMseqs2 easy-linclust);
    // a cluster is represented by a metaG CDS whenever it contains one
    //
    CATALOGUE_PREPARE(
        EXTRACT_TRANSCRIPTS.out.cds
            .join(EXTRACT_TRANSCRIPTS.out.edge, failOnMismatch: true)
            .join(TRANSDECODER_PREDICT.out.cds.join(TRANSDECODER_PREDICT.out.pep, failOnMismatch: true), remainder: true)
            .map { row -> [row[0], row[1], row[2], row.size() > 3 && row[3] ? row[3] : [], row.size() > 4 && row[4] ? row[4] : []] }
    )
    def ch_combined = CATALOGUE_PREPARE.out.fasta.branch { _meta, fa ->
        empty: fa.size() == 0
        ok   : true
    }
    ch_combined.empty.subscribe { meta, _fa -> log.warn("Group '${meta.id}': no CDS selected and no ORFs found, so its catalogue is empty") }
    MMSEQS_EASYLINCLUST(ch_combined.ok)
    CATALOGUE_FINALIZE(
        CATALOGUE_PREPARE.out.entries
            .join(ch_combined.ok, failOnMismatch: false)
            .join(MMSEQS_EASYLINCLUST.out.clusters, failOnMismatch: true)
            .join(EXTRACT_TRANSCRIPTS.out.cds_table, failOnMismatch: false)
            .join(ASSEMBLY.out.metag_contigs, failOnMismatch: false)
    )

    //
    // MODULES: quantify every metaT sample against its group's catalogue (salmon, no decoys) and merge
    //
    SALMON_INDEX(CATALOGUE_FINALIZE.out.fna.map { meta, fna -> [meta, fna, []] })
    def ch_index = SALMON_INDEX.out.index
        .join(CATALOGUE_FINALIZE.out.tx2gene, failOnMismatch: true)
        .join(CATALOGUE_FINALIZE.out.fna, failOnMismatch: true)
        .map { meta, index, tx2gene, fna -> [meta.id, meta, index, tx2gene, fna] }
    def ch_quant_in = ASSEMBLY.out.metat_reads
        .map { meta, reads -> [meta.group, meta, reads] }
        .combine(ch_index, by: 0)
        .multiMap { _group, meta, reads, gmeta, index, tx2gene, fna ->
            reads: [meta, reads]
            index: [gmeta, index, tx2gene, fna]
        }
    SALMON_QUANT(ch_quant_in.reads, ch_quant_in.index)
    MERGE_COUNTS(
        CATALOGUE_FINALIZE.out.tsv.map { meta, tsv -> [meta.id, meta, tsv] }
            .join(
                SALMON_QUANT.out.results
                    .map { meta, dir -> [meta.group, meta.id, dir] }
                    .groupTuple()
                    .map { group, samples, dirs ->
                        def sorted = [samples, dirs].transpose().sort { sample_dir -> sample_dir[0] }
                        [group, sorted.collect { sample_dir -> sample_dir[0] }, sorted.collect { sample_dir -> sample_dir[1] }]
                    },
                failOnMismatch: true
            )
            .map { _group, meta, tsv, samples, dirs -> [meta, tsv, samples, dirs] }
    )
    ch_multiqc_files = ch_multiqc_files.mix(FASTQC.out.zip.map{ _meta, file -> file })

    //
    // MultiQC inputs: salmon per sample, and a metaGT table per group (catalogue composition, extraction stats)
    //
    ch_multiqc_files = ch_multiqc_files.mix(SALMON_QUANT.out.results.map { _meta, dir -> dir })
    def mqc_header = [
        "# id: 'metagt_catalogue'",
        "# section_name: 'metaGT catalogue'",
        "# description: 'Per group: catalogue entries by origin, metagenome CDS covered/selected, transcripts sent to ORF calling, and the share of transcript bases explained by selected CDS.'",
        "# plot_type: 'table'",
        ['group', 'metaG_CDS', 'metaT_ORF', 'metaT_ORF_extends_metaG', 'CDS_covered', 'CDS_selected', 'transcripts',
         'transcripts_to_ORF_calling', 'transcript_bp_explained_pct'].join('\t'),
    ].join('\n')
    def ch_catalogue_mqc = CATALOGUE_FINALIZE.out.summary
        .join(EXTRACT_TRANSCRIPTS.out.summary, failOnMismatch: false)
        .map { meta, cat_summary, ext_summary ->
            def cat = cat_summary.readLines().drop(1).collectEntries { line -> def f = line.split('\t'); [(f[0]): f[1]] }
            // keys missing from a summary (e.g. in stub runs) count as 0
            def ext = ['bp_explained', 'bp_metag_unexplained', 'bp_metag_absent', 'cds_covered', 'cds_selected', 'transcripts',
                       'transcripts_to_orf_calling'].collectEntries { key -> [(key): 0L] } +
                      ext_summary.readLines().collectEntries { line -> def f = line.split('\t'); [(f[0]): f[1] as long] }
            def bp  = ext.bp_explained + ext.bp_metag_unexplained + ext.bp_metag_absent
            [meta.id, cat.metaG_CDS ?: 0, cat.metaT_ORF ?: 0, cat.metaT_ORF_extends_metaG ?: 0, ext.cds_covered, ext.cds_selected,
             ext.transcripts, ext.transcripts_to_orf_calling, bp ? String.format('%.1f', 100.0 * ext.bp_explained / bp) : 'NA'].join('\t')
        }
        .collectFile(name: 'metagt_catalogue_mqc.tsv', newLine: true, sort: true, seed: mqc_header)
    ch_multiqc_files = ch_multiqc_files.mix(ch_catalogue_mqc)
    ch_multiqc_files = ch_multiqc_files.mix(ASSEMBLY.out.strandedness_mqc)

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name:  'metagt_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'metagt'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )
    emit:multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
