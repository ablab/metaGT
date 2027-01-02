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

> [!NOTE]
> **v2.0.0** is a re-implementation of metaGT on the nf-core template, with a fixed algorithm, samplesheet input,
> co-assembly and a count matrix. The [CHANGELOG](CHANGELOG.md) lists every change, with a benchmark against v1 and
> the paper. v1 stays available as **v1.0.0** (tag `v1.0.0`, branch `legacy-v1`; needs Nextflow ≤ 25.04 and
> TransDecoder ≤ 5.5.0). It differs from the paper's description in the coverage threshold (0.25 vs 0.5) and in which
> transcripts get ORF calling, and stores minus-strand CDS antisense; see [docs/migration.md](docs/migration.md).

Pipeline steps:

1. Read QC ([`FastQC`](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/))
2. Metagenome (co-)assembly ([`metaSPAdes`](https://github.com/ablab/spades)) and metatranscriptome (co-)assembly
   ([`rnaSPAdes`](https://github.com/ablab/spades)) from paired-end reads
3. Gene prediction on the metagenome ([`pyrodigal`](https://github.com/althonos/pyrodigal))
4. Strandedness detection for `auto` samples, before the metatranscriptome assembly (salmon on a read subsample
   against the metagenome genes)
5. Transcript-to-metagenome alignment ([`minimap2`](https://github.com/lh3/minimap2)) and CDS extraction
6. ORFs from transcript sequence absent from the metagenome ([`TransDecoder`](https://github.com/TransDecoder/TransDecoder) or pyrodigal)
7. Dereplication ([`MMseqs2`](https://github.com/soedinglab/MMseqs2))
8. Quantification per sample and a merged count matrix ([`salmon`](https://github.com/COMBINE-lab/salmon))
9. Report ([`MultiQC`](http://multiqc.info/))

## Usage

> [!NOTE]
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/get_started/environment_setup/overview) on how to set-up Nextflow. Make sure to [test your setup](https://nf-co.re/docs/get_started/run-your-first-pipeline) with `-profile test` before running the workflow on actual data.

First, prepare a samplesheet: one row per paired-end read set or provided assembly, with a `group` for the samples
that share a co-assembly and a catalogue:

```csv title="samplesheet.csv"
sample,group,type,fastq_1,fastq_2,assembly,gff,strandedness
site1_dna,site1,metagenome,site1_dna_R1.fastq.gz,site1_dna_R2.fastq.gz,,,
site1_rna_t0,site1,metatranscriptome,site1_rna_t0_R1.fastq.gz,site1_rna_t0_R2.fastq.gz,,,reverse
site1_rna_t1,site1,metatranscriptome,site1_rna_t1_R1.fastq.gz,site1_rna_t1_R2.fastq.gz,,,reverse
```

Each group needs metagenome reads (or a metagenome assembly) and metatranscriptome reads. See the
[usage documentation](docs/usage.md) for all columns and rules, and [docs/migration.md](docs/migration.md) when
coming from v1 (including an advisory on antisense CDS in v1 catalogues).

Now, you can run the pipeline using:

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
