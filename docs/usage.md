# ablab/metagt: Usage

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Introduction

metaGT builds a gene catalogue from a metatranscriptome with the help of a metagenome from the same community, and
quantifies it in every metatranscriptome sample. Samples are organised in **groups**. Per group, all metagenome read
pairs are co-assembled (metaSPAdes), all metatranscriptome read pairs are co-assembled (rnaSPAdes), genes are
predicted on the metagenome (pyrodigal), and transcripts are aligned to the metagenome contigs (minimap2).
Metagenome CDS covered by transcripts replace the transcripts (partial, fragmented and over-extended transcripts all
yield the genomic CDS). Transcript sequence absent from the metagenome contributes ORFs (TransDecoder). The CDS and
ORFs are clustered (MMseqs2) into one catalogue per group, and each metatranscriptome sample of the group is
quantified against it (salmon).

## Samplesheet input

Pass a comma-separated samplesheet with a header row:

```bash
--input '[path to samplesheet file]'
```

| Column         | Required              | Description                                                                                                                             |
| -------------- | --------------------- | --------------------------------------------------------------------------------------------------------------------------------------- |
| `sample`       | yes                   | Sample name (no spaces). Rows with the same sample, group and type are runs of one sample and are concatenated.                         |
| `group`        | no (default `group1`) | Samples of one group share a co-assembly and a catalogue (letters, digits, `_`, `.`, `-`).                                              |
| `type`         | yes                   | `metagenome` or `metatranscriptome`.                                                                                                    |
| `fastq_1`      | reads rows            | Read 1 FASTQ (`.fq`/`.fastq`, optionally `.gz`).                                                                                        |
| `fastq_2`      | with `fastq_1`        | Read 2 FASTQ. **Paired-end reads only**: metaSPAdes accepts a single paired-end library, so single-end rows are rejected.               |
| `assembly`     | instead of reads      | A provided assembly (FASTA, optionally `.gz`): metagenome contigs/MAGs, or a metatranscriptome assembly.                                |
| `gff`          | no                    | Gene annotation for a provided metagenome `assembly`. Its seqids must be contig IDs of that FASTA. Skips gene prediction for the group. |
| `strandedness` | no (default `auto`)   | Metatranscriptome library: `auto`, `unstranded`, `forward` or `reverse` (as in nf-core/rnaseq; `reverse` = dUTP).                       |

An [example samplesheet](../assets/samplesheet.csv) is provided with the pipeline:

```csv title="samplesheet.csv"
sample,group,type,fastq_1,fastq_2,assembly,gff,strandedness
site1_dna,site1,metagenome,site1_dna_R1.fastq.gz,site1_dna_R2.fastq.gz,,,
site1_rna_t0,site1,metatranscriptome,site1_rna_t0_R1.fastq.gz,site1_rna_t0_R2.fastq.gz,,,reverse
site1_rna_t1,site1,metatranscriptome,site1_rna_t1_R1.fastq.gz,site1_rna_t1_R2.fastq.gz,,,reverse
site2_mags,site2,metagenome,,,site2_mags.fa.gz,site2_mags.gff,
site2_rna,site2,metatranscriptome,site2_rna_R1.fastq.gz,site2_rna_R2.fastq.gz,,,auto
```

### Rules checked before the run starts

- Every group needs at least one metagenome row (reads or assembly) and metatranscriptome **reads** (they are quantified).
- A row has reads or an assembly, not both. A file may appear only once.
- If a group provides a metagenome assembly, its metagenome reads are ignored (with a warning). If it provides a
  metatranscriptome assembly, rnaSPAdes is skipped but the metatranscriptome reads are still quantified.
- Either every metagenome assembly of a group has a `gff` or none has.
- The reads of one group and type are either all gzipped or all uncompressed.
- Several provided assemblies of a group are concatenated. Contig IDs get a `<sample>__` prefix only if they collide,
  and the GFF is rewritten to match.

### Translation tables in provided GFF files

For each CDS, metaGT uses a numeric `transl_table` attribute if present. Otherwise it reads the contig's translation table
from the Prodigal or Pyrodigal `# Sequence Data` and `# Model Data` comments. If neither source specifies a table,
metaGT warns once per input GFF and assumes table 11 for the affected CDS. The catalogue translator supports
tables 11, 4 and 25. For other numeric codes it preserves the table number but translates using table 11.

Providing a GFF skips gene prediction even if the file has no CDS features. Leave the `gff` column empty for all
assemblies in the group to run Pyrodigal.

### Strandedness

Runs of one sample must agree. If the samples of a group disagree, the group is assembled as unstranded (with a
warning). For a stranded group:

- rnaSPAdes runs with `--ss fr|rf`, so transcripts come out in sense orientation;
- only sense alignments count as coverage of a metagenome CDS;
- ORFs are called on the transcript strand only;
- salmon uses the matching library type.

`auto` (the default) is detected before the metatranscriptome is assembled, as in nf-core/rnaseq:

- the first 1M read pairs of each `auto` sample are mapped with salmon (`-l A`) to the group's metagenome CDS, which
  are in sense orientation (pyrodigal calls, or the provided GFF; at most 100 Mbp of CDS, longest contigs first);
- if at least `--stranded_threshold` (0.8) of the pairs have read 1 on the sense strand, the sample is `forward`; on
  the antisense strand, `reverse`; if the two shares are within `--unstranded_threshold` (0.1) of each other, it is
  `unstranded`;
- anything in between, or fewer than 1,000 pairs on metagenome CDS, is undetermined: the sample is processed as
  unstranded, with a warning;
- the detected value then counts as declared, so the group's rnaSPAdes run waits for it (the metagenome must be
  assembled and its genes called first) and samples that disagree fall back to unstranded.

The results are in `strandedness/` and in the MultiQC report. On the reverse-stranded HumanGut data detection found
96.8% of pairs antisense (`reverse`); processing it as stranded gave a 14% smaller catalogue (no antisense ORFs) and
1.6 points more reads mapped by salmon than processing it as unstranded.

Detection runs only for groups that assemble their metatranscriptome. With a **provided** metatranscriptome assembly,
`auto` is processed as unstranded (salmon still detects the library type for quantification); declare `forward` or
`reverse` only if the provided assembly is strand-specific, since its transcripts must then be in sense orientation.

### Shortcut flags (one group, no samplesheet)

For a single group, flags can replace `--input` (not combinable with it):

```bash
nextflow run ablab/metagt -profile docker --outdir results \
    --dna_reads 'data/dna_*_R{1,2}.fastq.gz' \
    --rna_reads 'data/rna_*_R{1,2}.fastq.gz' --rna_strandedness reverse
```

- `--dna_reads` / `--rna_reads` accept a glob with `{1,2}` in the file name. Each pair must be in the same directory.
  Each pair becomes one sample, named from the part before `{1,2}` with a trailing `_R`, `_` or `.` removed.
  If a name repeats, metaGT prefixes it with enough parent directories to distinguish the samples. For example,
  `1/data/reads_R{1,2}.fastq` and `2/data/reads_R{1,2}.fastq` become `1_data_reads` and `2_data_reads`.
  Use `--input` to choose names explicitly or combine several runs of one sample.
- `--genome` / `--transcriptome`: provided assemblies instead of reads (`--rna_reads` are still needed for quantification).
- `--rna_strandedness`: as the samplesheet column.

The pipeline writes the samplesheet it built to `<outdir>/pipeline_info/samplesheet.generated.csv` and validates it
like `--input`. Coming from v1: see [migration.md](migration.md). v1's `--gff`, `--sam`, `--yaml`, `--threshold` and `--cluster_idy` are gone: use the samplesheet
`gff` column, `--cds_min_coverage` and `--cluster_min_seq_id`.

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run ablab/metagt --input ./samplesheet.csv --outdir ./results  -profile docker
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run ablab/metagt -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
outdir: './results/'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull ablab/metagt
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [ablab/metagt releases page](https://github.com/ablab/metagt/releases) and find the latest pipeline version - numeric only (eg. `1.3.1`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow `24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
