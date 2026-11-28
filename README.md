# ablab/metagt

[![GitHub Actions CI Status](https://github.com/ablab/metagt/actions/workflows/nf-test.yml/badge.svg)](https://github.com/ablab/metagt/actions/workflows/nf-test.yml)
[![GitHub Actions Linting Status](https://github.com/ablab/metagt/actions/workflows/linting.yml/badge.svg)](https://github.com/ablab/metagt/actions/workflows/linting.yml)[![Cite with Zenodo](http://img.shields.io/badge/DOI-10.5281/zenodo.XXXXXXX-1073c8?labelColor=000000)](https://doi.org/10.5281/zenodo.XXXXXXX)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A525.10.4-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-4.2.2-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/4.2.2)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)
[![Launch on Seqera Platform](https://img.shields.io/badge/Launch%20%F0%9F%9A%80-Seqera%20Platform-%234256e7)](https://cloud.seqera.io/launch?pipeline=https://github.com/ablab/metagt)

## Introduction

**ablab/metagt** improves a de novo metatranscriptome assembly using a matched metagenome and quantifies gene
expression. Transcripts that cover genes predicted on the metagenome assembly are replaced by those genes' coding
sequences: partial, fragmented and over-extended transcripts all yield the proper CDS. Transcripts with no metagenome
counterpart contribute open reading frames instead. The resulting non-redundant gene catalogue is quantified for
every metatranscriptome sample.

> [!WARNING]
> **v2 is under development** on the `dev` branch: a re-implementation on the nf-core template, with a fixed
> algorithm, samplesheet input, co-assembly and a count matrix. Until it is released, use **v1.0.0** (tag `v1.0.0`,
> branch `legacy-v1`), the last v1 release. It differs from the paper's description in the coverage threshold
> (0.25 vs 0.5) and in which transcripts get ORF calling. v1 needs Nextflow ≤ 25.04 and TransDecoder ≤ 5.5.0.

Planned v2 steps:

1. Read QC ([`FastQC`](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/))
2. Metagenome (co-)assembly ([`metaSPAdes`](https://github.com/ablab/spades)) and metatranscriptome (co-)assembly
   ([`rnaSPAdes`](https://github.com/ablab/spades)) from paired-end reads
3. Gene prediction on the metagenome ([`pyrodigal`](https://github.com/althonos/pyrodigal))
4. Transcript-to-metagenome alignment ([`minimap2`](https://github.com/lh3/minimap2)) and CDS extraction
5. ORFs from transcript sequence absent from the metagenome ([`TransDecoder`](https://github.com/TransDecoder/TransDecoder) or pyrodigal)
6. Dereplication ([`MMseqs2`](https://github.com/soedinglab/MMseqs2))
7. Quantification per sample and a merged count matrix ([`salmon`](https://github.com/COMBINE-lab/salmon))
8. Report ([`MultiQC`](http://multiqc.info/))

## Usage

> [!NOTE]
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/get_started/environment_setup/overview) on how to set-up Nextflow. Make sure to [test your setup](https://nf-co.re/docs/get_started/run-your-first-pipeline) with `-profile test` before running the workflow on actual data.

<!-- TODO nf-core: Describe the minimum required steps to execute the pipeline, e.g. how to prepare samplesheets.
     Explain what rows and columns represent. For instance (please edit as appropriate):

First, prepare a samplesheet with your input data that looks as follows:

`samplesheet.csv`:

```csv
sample,fastq_1,fastq_2
CONTROL_REP1,AEG588A1_S1_L002_R1_001.fastq.gz,AEG588A1_S1_L002_R2_001.fastq.gz
```

Each row represents a fastq file (single-end) or a pair of fastq files (paired end).

-->

Now, you can run the pipeline using:

<!-- TODO nf-core: update the following command to include all required parameters for a minimal example -->

```bash
nextflow run ablab/metagt \
   -profile <docker/singularity/.../institute> \
   --input samplesheet.csv \
   --outdir <OUTDIR>
```

> [!WARNING]
> Please provide pipeline parameters via the CLI or Nextflow `-params-file` option. Custom config files including those provided by the `-c` Nextflow option can be used to provide any configuration _**except for parameters**_; see [docs](https://nf-co.re/docs/running/run-pipelines#using-parameter-files).

## Credits

ablab/metagt was originally written by Daria Shafranskaya and Andrey Prjibelski. v2 is maintained by Andrey Prjibelski.

## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](docs/CONTRIBUTING.md).

## Citations

If you use ablab/metagt for your analysis, please cite:

> Shafranskaya D, Kale V, Finn R, Lapidus AL, Korobeynikov A, Prjibelski AD. MetaGT: A pipeline for de novo assembly of
> metatranscriptomes with the aid of metagenomic data. _Front. Microbiol._ 2022;13:981458.
> doi: [10.3389/fmicb.2022.981458](https://doi.org/10.3389/fmicb.2022.981458)

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
