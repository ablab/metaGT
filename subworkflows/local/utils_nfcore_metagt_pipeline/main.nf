//
// Subworkflow with functionality specific to the ablab/metagt pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { samplesheetToList         } from 'plugin/nf-schema'
include { paramsHelp                } from 'plugin/nf-schema'
include { completionEmail           } from '../../nf-core/utils_nfcore_pipeline'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Boolean whether to validate parameters against the schema at runtime
    monochrome_logs   // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    input             //  string: Path to input samplesheet
    help              // boolean: Display help message and exit
    help_full         // boolean: Show the full help message
    show_hidden       // boolean: Show hidden parameters in the help message

    main:

    ch_versions = channel.empty()

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //

    def before_text = ""
    def after_text = ""
    if (monochrome_logs) {
        before_text = before_text.replaceAll(/\033\[[0-9;]*m/, '')
    }

    command = "nextflow run ${workflow.manifest.name} -profile <docker/singularity/.../institute> --input samplesheet.csv --outdir <OUTDIR>"

    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        before_text,
        after_text,
        command,
        null
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    //
    // Create channel from input file provided through params.input
    //

    // --input, or the shortcut flags (plan D10) that build a one-group samplesheet
    def shortcuts = [params.dna_reads, params.rna_reads, params.genome, params.transcriptome].any { v -> v }
    if (input && shortcuts) {
        error("Use either --input or the shortcut flags (--dna_reads/--rna_reads/--genome/--transcriptome), not both")
    }
    if (!input && !shortcuts) {
        error("Provide a samplesheet with --input, or --dna_reads (or --genome) plus --rna_reads")
    }
    def sheet = input ?: writeShortcutSamplesheet(params.dna_reads, params.rna_reads, params.genome, params.transcriptome, params.rna_strandedness, outdir)
    def validated = validateSamplesheet(samplesheetToList(sheet, "${projectDir}/assets/schema_input.json"))
    validated.warnings.each { msg -> log.warn(msg) }
    ch_samplesheet = channel.fromList(validated.rows)

    emit:
    samplesheet = ch_samplesheet
    versions    = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    email           //  string: email address
    email_on_fail   //  string: email address sent on pipeline failure
    plaintext_email // boolean: Send plain-text email instead of HTML
    outdir          //    path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output
    multiqc_report  //  string: Path to MultiQC report

    main:
    summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def multiqc_reports = multiqc_report.toList()

    //
    // Completion email and summary
    //
    workflow.onComplete {
        if (email || email_on_fail) {
            completionEmail(
                summary_params,
                email,
                email_on_fail,
                plaintext_email,
                outdir,
                monochrome_logs,
                multiqc_reports.isBound() ? multiqc_reports.getVal() : [],
            )
        }

        completionSummary(monochrome_logs)

    }

    workflow.onError {
        log.error "Pipeline failed. Please refer to troubleshooting docs for common issues: https://nf-co.re/docs/running/troubleshooting"
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Read pairs from a glob with '{1,2}' (e.g. 'data/*_R{1,2}.fastq.gz') -> [[sample, R1, R2], ...], sorted by sample.
// Keep unique file stems. For repeated stems include enough parent directories to distinguish the samples.
//
def readPairsFromGlob(String pattern, String flag) {
    def base = pattern.tokenize('/')[-1]
    if (pattern.count('{1,2}') != 1 || !base.contains('{1,2}')) {
        error("${flag} needs one '{1,2}' in the file name marking the read number, e.g. 'data/*_R{1,2}.fastq.gz'")
    }
    // files() returns a non-glob path even if it does not exist, so keep existing files only
    def r1 = files(pattern.replace('{1,2}', '1')).findAll { f -> f.exists() }
    def r2 = files(pattern.replace('{1,2}', '2')).findAll { f -> f.exists() }.toSet()
    if (!r1 && !r2) {
        error("${flag}: no files match '${pattern}'")
    }
    // Match the exact sibling path. Equal numbers of R1 and R2 files can still hide orphan mates.
    def suffix = base.substring(base.indexOf('{1,2}') + 5)
    def pairs = r1.collect { first ->
        def stem = first.name.substring(0, first.name.length() - suffix.length() - 1)
        def second = first.resolveSibling(stem + '2' + suffix)
        if (!r2.remove(second)) {
            error("${flag}: missing read 2 for '${first}' (expected '${second}')")
        }
        [stem.replaceAll(/(_R|_|\.)$/, ''), first, second]
    }
    if (r2) {
        error("${flag}: missing read 1 for '${r2.first()}'")
    }

    def named = pairs.groupBy { pair -> pair[0] }.collectMany { sample, group ->
        if (group.size() == 1) {
            return group
        }
        def parents = group.collect { pair -> pair[1].parent.toString().tokenize('/') }
        def maxDepth = parents.collect { parts -> parts.size() }.max()
        def prefixes = (1..maxDepth).findResult { depth ->
            def names = parents.collect { parts -> parts.takeRight(depth).join('_').replaceAll(/[^A-Za-z0-9_.-]/, '_') }
            names.toSet().size() == group.size() ? names : null
        }
        if (!prefixes) {
            error("${flag}: cannot distinguish samples named '${sample}'. Use --input to assign sample names.")
        }
        return group.withIndex().collect { pair, i -> [prefixes[i] + '_' + sample, pair[1], pair[2]] }
    }
    // A generated name can also collide with a unique file stem.
    named.countBy { pair -> pair[0] }.each { sample, n ->
        if (n > 1) {
            error("${flag}: ambiguous sample name '${sample}'. Use --input to assign sample names.")
        }
    }
    return named.sort { pair -> pair[0] }
}

//
// Shortcut flags (plan D10) -> samplesheet in <outdir>/pipeline_info/ (one group, 'group1'); validated like --input.
//
def writeShortcutSamplesheet(dna_reads, rna_reads, genome, transcriptome, rna_strandedness, outdir) {
    def rows = []
    if (dna_reads) {
        readPairsFromGlob(dna_reads, '--dna_reads').each { pair -> rows << [pair[0], 'metagenome', pair[1], pair[2], '', ''] }
    }
    if (genome) {
        rows << [file(genome).simpleName, 'metagenome', '', '', file(genome, checkIfExists: true), '']
    }
    if (rna_reads) {
        readPairsFromGlob(rna_reads, '--rna_reads').each { pair -> rows << [pair[0], 'metatranscriptome', pair[1], pair[2], '', rna_strandedness] }
    }
    if (transcriptome) {
        rows << [file(transcriptome).simpleName, 'metatranscriptome', '', '', file(transcriptome, checkIfExists: true), '']
    }
    def sheet = file("${outdir}/pipeline_info/samplesheet.generated.csv")
    sheet.parent.mkdirs()
    sheet.text = (['sample,group,type,fastq_1,fastq_2,assembly,gff,strandedness'] +
        rows.collect { r -> [r[0], 'group1', r[1], r[2], r[3], r[4], '', r[5]].join(',') }).join('\n') + '\n'
    log.info("Samplesheet built from the shortcut flags: ${sheet}")
    return sheet.toString()
}

// A samplesheet cell is empty when nf-schema gives [] (or null/'')
def isSetValue(v) {
    return v != null && v != [] && v.toString() != ''
}

def baseFileName(v) {
    return v instanceof Path ? v.name : v.toString().tokenize('/')[-1]
}

//
// Validate the whole samplesheet (rows from samplesheetToList: [meta, fastq_1, fastq_2, assembly, gff]).
// Per-row rules live in assets/schema_input.json; the cross-row rules are here. Returns
// [rows: rows with meta.single_end/group_strandedness/assemble/detect_strandedness/group_detect/group_metat_samples
// added, warnings: list of messages].
// meta.assemble: the row's reads go into the group's co-assembly (false when the group provides that assembly).
// meta.detect_strandedness: an 'auto' metaT sample of a group that assembles its metatranscriptome; group_detect:
// the group has such samples (its strandedness is resolved after detection); group_metat_samples: its metaT samples.
//
def validateSamplesheet(List rows) {
    def errors   = []
    def warnings = []

    rows.each { row ->
        def (meta, fq1, _fq2, asm, gff) = row
        if (isSetValue(fq1) && isSetValue(asm)) {
            errors << "Sample '${meta.id}' (${meta.type}): a row has either reads or an assembly, not both"
        }
        if (isSetValue(gff) && meta.type != 'metagenome') {
            errors << "Sample '${meta.id}': 'gff' is only allowed with a metagenome assembly"
        }
    }

    // The same file must not appear twice
    def files = rows.collectMany { row -> row[1..3].findAll { v -> isSetValue(v) }.collect { v -> v.toString() } }
    files.countBy { f -> f }.findAll { _f, n -> n > 1 }.each { f, _n -> errors << "File used more than once: ${f}" }

    def groupStrandedness = [:]
    def groupMetatSamples = [:]  // [group: number of metaT samples with reads]
    def groupDetect = [:]        // [group: strandedness of its 'auto' samples is detected before assembly]
    def groupHasAsm = [:]   // [group: [type: true]] -> reads of that type are not assembled
    rows.groupBy { row -> row[0].group }.each { group, grows ->
        def metag      = grows.findAll { row -> row[0].type == 'metagenome' }
        def metat      = grows.findAll { row -> row[0].type == 'metatranscriptome' }
        def metagAsm   = metag.findAll { row -> isSetValue(row[3]) }
        def metagReads = metag.findAll { row -> isSetValue(row[1]) }
        def metatReads = metat.findAll { row -> isSetValue(row[1]) }
        if (!metag) {
            errors << "Group '${group}': needs at least one metagenome row (reads or assembly)"
        }
        if (!metatReads) {
            errors << "Group '${group}': needs metatranscriptome reads (they are quantified against the catalogue)"
        }
        groupHasAsm[group] = [
            metagenome       : metagAsm as boolean,
            metatranscriptome: metat.any { row -> isSetValue(row[3]) },
        ]
        def withGff = metagAsm.collect { row -> isSetValue(row[4]) }.unique()
        if (withGff.size() > 1) {
            errors << "Group '${group}': either every metagenome assembly has a 'gff' or none does"
        }
        if (metagAsm && metagReads) {
            warnings << "Group '${group}': a metagenome assembly is provided, so its metagenome reads are ignored"
        }
        ['metagenome', 'metatranscriptome'].each { type ->
            def gz = grows.findAll { row -> row[0].type == type && isSetValue(row[1]) }
                .collectMany { row -> [row[1], row[2]] }
                .collect { f -> baseFileName(f).endsWith('.gz') }
                .unique()
            if (gz.size() > 1) {
                errors << "Group '${group}': ${type} reads mix gzipped and uncompressed FASTQ; use one or the other"
            }
        }
        // One strandedness per group for assembly; disagreeing samples fall back to unstranded.
        // A group that assembles its metatranscriptome and has 'auto' samples stays 'auto' here: those samples are
        // detected (STRANDEDNESS_DETECT) and the group is resolved after detection, with the same rule.
        def strand = metatReads.collect { row -> row[0].strandedness }.unique()
        metatReads.groupBy { row -> row[0].id }.each { sample, srows ->
            if (srows.collect { row -> row[0].strandedness }.unique().size() > 1) {
                errors << "Sample '${sample}' (group '${group}'): its read rows disagree on strandedness"
            }
        }
        groupMetatSamples[group] = metatReads.collect { row -> row[0].id }.unique().size()
        groupDetect[group] = 'auto' in strand && !groupHasAsm[group].metatranscriptome
        if (groupDetect[group]) {
            groupStrandedness[group] = 'auto'
        } else if (strand.size() > 1) {
            warnings << "Group '${group}': metatranscriptome samples disagree on strandedness (${strand.join(', ')}); assembling as unstranded"
            groupStrandedness[group] = 'unstranded'
        } else {
            groupStrandedness[group] = strand ? strand[0] : 'auto'
        }
    }

    if (errors) {
        error("Samplesheet check failed:\n  - " + errors.unique().join("\n  - "))
    }
    def out = rows.collect { row ->
        def (meta, fq1, fq2, asm, gff) = row
        def assemble = isSetValue(fq1) && !groupHasAsm[meta.group][meta.type]
        // detect: an 'auto' metaT sample whose group assembles its metatranscriptome (strandedness decides how)
        def detect   = assemble && meta.type == 'metatranscriptome' && meta.strandedness == 'auto'
        [meta + [single_end: false, group_strandedness: groupStrandedness[meta.group], assemble: assemble,
                 detect_strandedness: detect, group_detect: groupDetect[meta.group],
                 group_metat_samples: groupMetatSamples[meta.group]], fq1, fq2, asm, gff]
    }
    return [rows: out, warnings: warnings]
}

//
// Strandedness of one sample from salmon's lib_format_counts.json (parsed into a map) of a detection run against
// sense-oriented metagenome CDS (STRANDEDNESS_DETECT). Concordant pairs only: ISF = read 1 on the sense strand,
// ISR = antisense; orphan mates (SF/SR) mix read 1 and read 2, so they say nothing. nf-core/rnaseq's rule:
// a strand share >= stranded_threshold -> forward/reverse; shares within unstranded_threshold of each other ->
// unstranded; anything else, or fewer than min_pairs pairs, is undetermined and processed as unstranded.
// Returns [strandedness, determined, pairs, sense_pct].
//
def strandednessFromSalmon(Map counts, Number stranded_threshold, Number unstranded_threshold, Number min_pairs = 1000) {
    // Number, not double/long: nf-test function tests on Nextflow 25.10 pass 0.8 as a BigDecimal without coercion
    def stranded   = stranded_threshold as double
    def unstranded = unstranded_threshold as double
    def sense     = (counts?.ISF ?: 0) as long
    def antisense = (counts?.ISR ?: 0) as long
    def pairs     = sense + antisense
    if (pairs < (min_pairs as long)) {
        return [strandedness: 'unstranded', determined: false, pairs: pairs, sense_pct: pairs ? 100.0 * sense / pairs : null]
    }
    def f = sense / (pairs as double)
    def r = antisense / (pairs as double)
    def strandedness = f >= stranded ? 'forward'
        : r >= stranded ? 'reverse'
        : Math.abs(f - r) <= unstranded ? 'unstranded'
        : null
    return [strandedness: strandedness ?: 'unstranded', determined: strandedness != null, pairs: pairs, sense_pct: 100.0 * f]
}

//
// Read a lib_format_counts.json into a map; an empty or missing file (stub runs) gives an empty map
//
def readLibFormatCounts(json) {
    def text = json ? file(json.toString()).text.trim() : ''
    return text ? (new groovy.json.JsonSlurper().parseText(text) as Map) : [:]
}

//
// Generate methods description for MultiQC
//
def toolCitationText() {
    def citation_text = [
            "Tools used in the workflow included:",
            "FastQC (Andrews 2010),",
            "SPAdes (metaSPAdes, rnaSPAdes; Nurk et al. 2017, Bushmanova et al. 2019, Prjibelski et al. 2020),",
            "Pyrodigal (Larralde 2022) / Prodigal (Hyatt et al. 2010),",
            "minimap2 (Li 2018),",
            "SAMtools (Danecek et al. 2021),",
            "TransDecoder (Haas and Papanicolaou),",
            "MMseqs2 (Steinegger and Söding 2017, 2018),",
            "Salmon (Patro et al. 2017),",
            "MultiQC (Ewels et al. 2016)",
            "."
        ].join(' ').trim()

    return citation_text
}

def toolBibliographyText() {
    def reference_text = [
            "<li>Andrews S, (2010) FastQC, URL: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/).</li>",
            "<li>Nurk S, Meleshko D, Korobeynikov A, Pevzner PA (2017). metaSPAdes: a new versatile metagenomic assembler. Genome Research, 27(5), 824-834. doi: 10.1101/gr.213959.116</li>",
            "<li>Bushmanova E, Antipov D, Lapidus A, Prjibelski AD (2019). rnaSPAdes: a de novo transcriptome assembler and its application to RNA-Seq data. GigaScience, 8(9), giz100. doi: 10.1093/gigascience/giz100</li>",
            "<li>Prjibelski A, Antipov D, Meleshko D, Lapidus A, Korobeynikov A (2020). Using SPAdes De Novo Assembler. Current Protocols in Bioinformatics, 70(1), e102. doi: 10.1002/cpbi.102</li>",
            "<li>Larralde M (2022). Pyrodigal: Python bindings and interface to Prodigal, an efficient method for gene prediction in prokaryotes. Journal of Open Source Software, 7(72), 4296. doi: 10.21105/joss.04296</li>",
            "<li>Hyatt D, Chen GL, LoCascio PF, Land ML, Larimer FW, Hauser LJ (2010). Prodigal: prokaryotic gene recognition and translation initiation site identification. BMC Bioinformatics, 11, 119. doi: 10.1186/1471-2105-11-119</li>",
            "<li>Li H (2018). Minimap2: pairwise alignment for nucleotide sequences. Bioinformatics, 34(18), 3094-3100. doi: 10.1093/bioinformatics/bty191</li>",
            "<li>Danecek P, Bonfield JK, Liddle J, et al. (2021). Twelve years of SAMtools and BCFtools. GigaScience, 10(2), giab008. doi: 10.1093/gigascience/giab008</li>",
            "<li>Haas BJ, Papanicolaou A. TransDecoder, URL: https://github.com/TransDecoder/TransDecoder</li>",
            "<li>Steinegger M, Söding J (2017). MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets. Nature Biotechnology, 35(11), 1026-1028. doi: 10.1038/nbt.3988</li>",
            "<li>Steinegger M, Söding J (2018). Clustering huge protein sequence sets in linear time. Nature Communications, 9(1), 2542. doi: 10.1038/s41467-018-04964-5</li>",
            "<li>Patro R, Duggal G, Love MI, Irizarry RA, Kingsford C (2017). Salmon provides fast and bias-aware quantification of transcript expression. Nature Methods, 14(4), 417-419. doi: 10.1038/nmeth.4197</li>",
            "<li>Ewels, P., Magnusson, M., Lundin, S., & Käller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics , 32(19), 3047–3048. doi: /10.1093/bioinformatics/btw354</li>"
        ].join(' ').trim()

    return reference_text
}

def methodsDescriptionText(mqc_methods_yaml) {
    // Convert  to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        // Using a loop to handle multiple DOIs
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        // Removing ` ` since the manifest.doi is a string and not a proper list
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    } else meta["doi_text"] = ""
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references
    meta["tool_citations"] = ""
    meta["tool_bibliography"] = ""

    meta["tool_citations"] = toolCitationText().replaceAll(", \\.", ".").replaceAll("\\. \\.", ".").replaceAll(", \\.", ".")
    meta["tool_bibliography"] = toolBibliographyText()


    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}
