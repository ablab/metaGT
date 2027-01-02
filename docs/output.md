# ablab/metagt: Output

## Introduction

This document describes the output produced by the pipeline. Most of the plots are taken from the MultiQC report, which summarises results at the end of the pipeline.

The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory.

## Pipeline overview

Results are written per group (`<group>` below) under `--outdir`:

- [FastQC](#fastqc): raw read QC
- [Assembly](#assembly): co-assemblies
- [Genes](#genes): metagenome gene prediction
- [Strandedness](#strandedness): detected strandedness of `auto` samples
- [Extraction](#extraction): which metagenome CDS were selected and how each transcript was explained
- [Catalogue](#catalogue): the gene catalogue
- [Quantification](#quantification): per-sample salmon results and count matrices
- [MultiQC](#multiqc): report
- [Pipeline information](#pipeline-information)

### FastQC

<details markdown="1">
<summary>Output files</summary>

- `fastqc/`: `<group>_<metaG|metaT>_<sample>[_runN]_fastqc.{html,zip}` per read pair.

</details>

### Assembly

<details markdown="1">
<summary>Output files</summary>

- `assembly/<group>/`
  - `<group>.metagenome.scaffolds.fa.gz`, `<group>.metagenome.assembly.gfa.gz`, `<group>.metagenome.spades.log`: metaSPAdes co-assembly.
  - `<group>.metatranscriptome.transcripts.fa.gz`, `<group>.metatranscriptome.assembly.gfa.gz`, `<group>.metatranscriptome.spades.log`: rnaSPAdes co-assembly.

Not written for the types a group provides as `assembly`.

</details>

### Genes

<details markdown="1">
<summary>Output files</summary>

- `genes/<group>/<group>.metagenome.{gff.gz,faa.gz}`: pyrodigal (`-p meta`) genes on the metagenome assembly. Not
  written when the group provides a `gff`.

</details>

### Strandedness

<details markdown="1">
<summary>Output files</summary>

- `strandedness/strandedness.tsv`: one row per detected sample (strandedness `auto` in a group that assembles its
  metatranscriptome): `group`, `sample`, `pairs_on_metagenome_cds` (of the first 1M pairs), `sense_pct` (pairs with read
  1 on the sense strand of a metagenome CDS), `strandedness` (the value used: `forward`, `reverse` or `unstranded`) and
  `determined` (`no` when the shares fell between the thresholds or too few pairs mapped; processed as unstranded).
- `strandedness/<group>/<group>_<sample>.lib_format_counts.json`: salmon's orientation counts behind it (`ISF`, `ISR`).

Not written when no sample is detected. The same table is in the MultiQC report.

</details>

### Extraction

<details markdown="1">
<summary>Output files</summary>

- `extraction/<group>/`
  - `<group>.cds.tsv`: every metagenome CDS covered by at least one transcript. Columns: covered fraction, whether it
    was selected (coverage ≥ `--cds_min_coverage`; `short_partial` = rejected by `--min_partial_cds_len`), partial
    flags, genetic code, supporting transcripts.
  - `<group>.transcripts.tsv`: per transcript, the bases explained by selected CDS, aligned to the metagenome but
    unexplained, and absent from the metagenome; the CDS it supports; the segments sent to ORF calling.
  - `<group>.edge.tsv`: transcripts that continue past a contig end where a metagenome gene is truncated.
    `cds_start_on_transcript`, `cds_end_on_transcript` and `cds_strand_on_transcript` describe the aligned part of
    the CDS on the assembled transcript. A reverse alignment flips the CDS strand.
  - `<group>.summary.tsv`: counts behind the MultiQC table.

</details>

### Catalogue

<details markdown="1">
<summary>Output files</summary>

- `catalogue/<group>/`
  - `<group>.catalogue.fna` / `.faa`: one entry per cluster, in coding orientation; proteins use the contig's genetic code.
  - `<group>.catalogue.tsv`: per entry, the label (`metaG_CDS`, `metaT_ORF`, `metaT_ORF_extends_metaG`), contig
    coordinates (and the provided sample it came from), covered fraction, supporting transcripts, ORF coordinates on
    its transcript, cluster size and members. `partial` is the gene caller's flag for metagenome CDS, in **contig**
    orientation (prodigal convention): `00` complete, `10` runs off the contig's left end, `01` off the right end,
    `11` both (the gene spans the whole contig). On a `+` gene the left digit means "no start codon" and the right
    "no stop codon"; on a `-` gene it is the other way round. Only a CDS with a start codon has its first codon
    translated as `M` (alternative starts such as GTG included); a CDS without one starts mid-protein.
  - `<group>.members.tsv`: every clustered candidate and its catalogue entry.
  - `<group>.tx2gene.tsv`, `<group>.catalogue_summary.tsv`: helper files.

A cluster is represented by a metagenome CDS whenever it contains one. At a contig end, a transcript ORF can
replace a selected truncated CDS if it is longer, spans the entire projected CDS interval and agrees with the
projected strand. The catalogue marks these extensions as `metaT_ORF_extends_metaG`.

If an otherwise eligible ORF conflicts with the projected strand of any such CDS, metaGT excludes that ORF before
clustering. The CDS remains a candidate unless a different compatible ORF replaces it. A CDS with unknown strand
cannot trigger either replacement or exclusion.

</details>

### Quantification

<details markdown="1">
<summary>Output files</summary>

- `quantification/<group>/`
  - `<group>.counts.tsv` / `<group>.tpm.tsv`: catalogue entries × metatranscriptome samples (salmon NumReads / TPM).
    TPM is unreliable for entries shorter than the fragment length.
  - `<group>.quant_summary.tsv`: per sample, the mapping rate, library type, strand bias and inconsistent/orphan fragments.
  - `<group>_<sample>/`: salmon output (`quant.sf`, `lib_format_counts.json`, `aux_info/`, `logs/`).

</details>

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: directory containing static images from the report in various formats.

</details>

[MultiQC](http://multiqc.info) is a visualization tool that generates a single HTML report summarising all samples in your project. Most of the pipeline QC results are visualised in the report and further statistics are available in the report data directory.

Results generated by MultiQC collate pipeline QC from supported tools e.g. FastQC. The pipeline has special steps which also allow the software versions to be reported in the MultiQC output for future traceability. For more information about how to use MultiQC reports, see <http://multiqc.info>.

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `software_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameter's are used when running the pipeline.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used by the pipeline run: `params.json`.

</details>

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.
