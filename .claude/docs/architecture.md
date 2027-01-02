# metaGT — architecture of the current implementation

Snapshot: commit `70395bb` (2023-03-03), the last commit before the revamp. This code now lives only in branch
`legacy-v1` and tag `v1.0.0`. `dev` holds the v2 skeleton (see ../CLAUDE.md).
This file describes what the code **does**, including its quirks. Bugs are catalogued
separately in [bugs.md](bugs.md); the fix roadmap is in [revamp-plan.md](revamp-plan.md).

## 1. What the pipeline is for

metaGT improves a de novo **metatranscriptome (metaT) assembly** using a matched
**metagenome (metaG)** from the same community (Shafranskaya & Prjibelski, _Front. Microbiol._ 2022,
doi:10.3389/fmicb.2022.981458).

The method in brief:

1. Assemble the metaT (rnaSPAdes) and the metaG (metaSPAdes), or take existing assemblies.
2. Predict genes on the metaG (Prokka).
3. Align transcripts to metaG contigs (minimap2).
4. Every metaG CDS that is sufficiently covered by transcript alignments is "expressed".
   Its sequence comes **from the metagenome**, which is usually more complete and less chimeric
   than the transcript.
5. Transcripts that do not overlap any expressed CDS ("unused" transcripts) get ORFs
   called with TransDecoder, so genes absent from the metaG are not lost.
6. Covered CDS and the extra ORFs are pooled and deduplicated with MMseqs2 linclust at 90% nt identity.
   The representative set is the final "improved transcriptome" (a CDS catalogue).
7. If RNA reads are available, quantify them against that catalogue with kallisto.

> Steps 4–5 **are** the paper's "transcript correction" (maintainer, 2026-11-27). Taking the genomic CDS
> fixes transcripts that cover a gene partially, in fragments, or with intergenic/operon excess. The paper's
> RNA-prioritised consensus was never implemented. The paper's threshold is 50%; the code uses 25%.
> Minus-strand CDS are currently written antisense (bugs.md C13). Synthetic check: bugs.md §H.

## 2. Data flow

```
 --rna_reads ─┬─► FASTQC (ASSEMBLY_TRANSCRIPTOME)
              └─► SPADES --rna ───────────────► {id}.transcripts.fa ─┐
 --transcriptome (takes precedence over assembling rna_reads) ───────┤ ch_transcriptome
                                                                     │
 --dna_reads ─┬─► FASTQC (ASSEMBLY_GENOME)                           │
              └─► SPADES --meta --only-assembler ─► {id}.scaffolds.fa┤ ch_genome
 --genome (used only if --dna_reads is absent) ──────────────────────┤
                                                                     │
 MINIMAP2(genome, transcriptome)  minimap2 -aY --MD | samtools sort ─► ch_align (BAM)
   └ or --sam (file used as-is)                                      │
 PROKKA(genome) --metagenome ─────────────────────────────────────► ch_genome_gff
   └ or --gff                                                        │
                                                                     ▼
 COVERED_CDS(bam, gff, genome, transcriptome)
   samtools index; extract_covered_cds.py ─► {id}_covered_cds.fasta  (CDS seqs from genome)
                                          ─► {id}_covered_cds.csv    (TSV: CDS id, covered fraction)
                                          ─► {id}_covered_cds.used_contigs.list (not published)
   extract_unused.py ─────────────────────► unaligned.transcripts.fasta
                                                                     │
 TRANSDECODER(unaligned.transcripts.fasta)  TransDecoder.LongOrfs only
   ─► {id}_cds_from_all_transcripts.fasta (= longest_orfs.cds)       │
                                                                     ▼
 MMSEQS_CLUSTER(covered_cds.fasta, transdecoder cds)
   cat | mmseqs easy-linclust --min-seq-id $cluster_idy --cov-mode 1 --seq-id-mode 2 --cluster-mode 0
   ─► {id}.rep_seq.fasta    ← main product
                                                                     │ (only if --rna_reads)
 KALLISTO_INDEX(rep_seq) ─► index
 KALLISTO_QUANT(index, rna_reads) ─► abudance.tsv   (sic)
```

All channel elements are `[meta, file]` tuples. `meta` is `[id: <basename or pair key>, ...]`.
The extra keys are inconsistent: `yaml:false` for read channels and `single_end:false` for file channels.
Nothing reads either key; `params.yaml` is used instead.

**Multi-sample semantics are undefined.** Every input is turned into a queue channel and the
processes zip them by arrival order. That works only for exactly one genome + one transcriptome
(+ one read set). See bugs.md §B (B1–B3).

## 3. Input-mode resolution (`main.nf:115-176`)

| Side           | Rule                                                                                                                                                                        |
| -------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| RNA            | `--transcriptome` wins. Otherwise `--rna_reads` is assembled with rnaSPAdes. Neither → `exit 1`.                                                                            |
| DNA            | `--dna_reads` wins and is assembled with metaSPAdes, even if `--genome` is also given (opposite precedence to the RNA side). Neither → `exit 1`.                            |
| Alignment      | `--sam` file is used verbatim (must actually be a coordinate-sorted BAM). Otherwise MINIMAP2.                                                                               |
| Annotation     | `--gff` is used verbatim. Otherwise PROKKA.                                                                                                                                 |
| Quantification | Only when `--rna_reads` is given. Reads are reused even when `--transcriptome` is also given.                                                                               |
| `--yaml`       | Undeclared flag. Read globs then point to SPAdes-style YAML dataset files (one YAML = one sample). SPAdes gets `--dataset`; FastQC/kallisto get `` `parse_yaml.py file` ``. |

## 4. Parameters

| Param                                    | Default                            | Declared in config | In schema                     | Used in                                                     |
| ---------------------------------------- | ---------------------------------- | ------------------ | ----------------------------- | ----------------------------------------------------------- |
| `dna_reads`, `rna_reads`                 | null                               | yes                | yes (default `"null"` string) | main.nf                                                     |
| `transcriptome`, `genome`                | null                               | yes                | yes (default `"null"` string) | main.nf                                                     |
| `sam`, `gff`                             | null                               | yes                | yes                           | main.nf                                                     |
| `cluster_idy`                            | 0.9                                | yes                | yes                           | mmseqs.nf                                                   |
| `outdir`, `publish_dir_mode`, `tracedir` | `./results`, copy                  | yes                | yes                           | everywhere                                                  |
| `max_cpus/memory/time`                   | 16 / 16.GB / 240.h                 | yes                | yes (schema says 128.GB)      | `check_max`                                                 |
| `yaml`                                   | —                                  | **no**             | **no**                        | fastqc, spades, kallisto modules                            |
| `threshold`                              | —                                  | **no**             | **no**                        | covered_cds.nf (computed into `treshhold`, never passed on) |
| `prefix`                                 | —                                  | **no**             | **no**                        | mmseqs.nf                                                   |
| `singularity_pull_docker_container`      | —                                  | **no**             | **no**                        | spades/fastqc container choice                              |
| `spades_hmm`, `options`                  | via `addParams`                    | module-scoped      | —                             | spades + all modules                                        |
| `enable_conda`                           | false (`-profile conda` sets true) | yes                | yes                           | conda directives in prokka/spades/fastqc                    |
| email/config_profile/etc.                | nf-core boilerplate                | yes                | yes                           | main.nf                                                     |

Hard-coded algorithm constants (not exposed as params):

- CDS coverage threshold: `0.25`, strict `>`. Python default in `extract_covered_cds.py`.
- Unused-transcript filters: length ≥ 300 and k-mer cov ≥ 1, **parsed from SPAdes header fields**
  (`extract_unused.py`).
- TransDecoder: defaults (min ORF 100 aa, both strands, universal code), and no `Predict` step.
- MMseqs2: `-c` left at its 0.8 default with `--cov-mode 1` (coverage of target).
- minimap2: no `-x` preset (default parameters).
- metaSPAdes: `--only-assembler` (no read error correction).

## 5. Outputs (publishDir layout)

Every module uses the old nf-core `saveFiles()` helper. The directory is
`getSoftwareName(task.process)`, i.e. the first `_`-token of the process name, lowercased.
`publish_by_id` is never set, so all samples land in the same flat directory.

| Dir              | Contents                                                                                           | From                                                     |
| ---------------- | -------------------------------------------------------------------------------------------------- | -------------------------------------------------------- |
| `spades/`        | `{id}.scaffolds.fa`, `.contigs.fa`, `.transcripts.fa`, `.assembly.gfa`, `.spades.log`, …           | **both** metaSPAdes and rnaSPAdes (collide if ids match) |
| `fastqc/`        | `{id}_1_fastqc.{html,zip}`                                                                         | both DNA and RNA reads (collide if ids match)            |
| `minimap2/`      | `{genome_id}.align.sorted.bam`, `{transcriptome_id}.all_transcripts.fasta` (unused, IDs truncated) | MINIMAP2                                                 |
| `prokka/`        | `{id}.gff`, `{id}.ffn`                                                                             | PROKKA                                                   |
| `covered/`       | `{id}_covered_cds.fasta`, `{id}_covered_cds.csv` (TSV), `unaligned.transcripts.fasta`              | COVERED_CDS (`COVERED_CDS` → "covered")                  |
| `transdecoder/`  | `{id}_cds_from_all_transcripts.fasta`                                                              | TRANSDECODER                                             |
| `rep_seq/`       | `{id}.rep_seq.fasta` (**main result**)                                                             | MMSEQS_CLUSTER (hard-coded dir)                          |
| `kallisto/`      | `index`, `abudance.tsv`                                                                            | KALLISTO_INDEX/QUANT                                     |
| `pipeline_info/` | timeline/report/trace/dag, `pipeline_report.{html,txt}`                                            | Nextflow + onComplete                                    |

The MMseqs2 cluster membership TSV (`res_cluster.tsv`) is **not** kept. A final representative
cannot be traced back to the CDS or transcripts it absorbed.

## 6. Repository layout

```
main.nf                     everything top-level: help, schema validation, param summary,
                            a dead DSL1 process (get_software_versions), includes, workflow,
                            onComplete (email + report) / onError
nextflow.config             params, profiles (conda/docker/singularity/podman/shifter/charliecloud/
                            test/test_full/debug), check_max(), manifest, trace/report/dag
conf/base.config            default resources (16 cpu, 7 GB, 4 h, ×attempt). Labels are defined but
                            no process uses them. Header still says "GraphAMR"
conf/test.config            genome + transcriptome only (no reads → SPAdes/FastQC/kallisto untested)
conf/test_full.config       untouched nf-core template (exoseq/methylseq data, input_paths): non-functional
environment.yml             single conda env for all local modules under -profile conda
nextflow_schema.json        nf-core schema v1 (draft-07). $id points to nf-core/metaGT
lib/                        nf-core template Groovy (Headers = nf-core ASCII logo,
                            NfcoreSchema + nfcore_external_java_deps.jar for JSON-schema validation)
modules/local/              PROKKA, MINIMAP2, COVERED_CDS, TRANSDECODER, MMSEQS_CLUSTER, KALLISTO_*
                            + functions.nf (copy of nf-core module helpers)
modules/nf-core/software/   vendored early-2021 nf-core SPADES (3.15.0) and FASTQC (0.11.9),
                            locally modified for --yaml; process labels commented out
subworkflows/local/         ASSEMBLY_GENOME, ASSEMBLY_TRANSCRIPTOME (FASTQC + SPADES each)
bin/                        python helpers (on PATH inside tasks)
assets/                     nf-core email/multiqc templates; logo belongs to GraphAMR
data/                       toy test data: genome.fasta (2 contigs, ~900 bp),
                            transcriptome.fasta (4 rnaSPAdes transcripts)
```

Every module follows the pre-Dec-2021 nf-core DSL2 convention:
`params.options = [:]; options = initOptions(params.options)` at module top level, and options are
injected with `include { X } from '...' addParams(options: [...])`. Nextflow ≥ 25.10 rejects this
convention; see bugs.md §A.

## 7. Helper scripts (`bin/`)

| Script                             | Used                               | What it does                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                              |
| ---------------------------------- | ---------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `extract_covered_cds.py`           | COVERED_CDS                        | Builds an on-disk gffutils SQLite DB (`./db`) from the GFF. For every `CDS` feature, it opens the BAM, fetches overlapping alignments, and computes the fraction of CDS bases spanned by `[reference_start, reference_end)` of any alignment. This counts secondary/supplementary alignments, applies no MAPQ/identity filter, and treats deletions as covered. CDS with fraction `> threshold` (0.25) are extracted from the genome with `Feature.sequence(fasta_path, use_strand)` (pyfaidx). The query names of **all** alignments overlapping an extracted CDS go to `used_contigs.list`. Parallelised with `multiprocessing.Pool.starmap` over all CDS. Writes `.fasta`, `.csv` (TSV of every CDS → fraction), `.used_contigs.list`. |
| `extract_unused.py`                | COVERED_CDS                        | Keeps transcripts that are not in `used_contigs.list` **and** have `int(id.split('_')[3]) >= 300` and `float(id.split('_')[5]) >= 1`, i.e. SPAdes `NODE_n_length_L_cov_C` headers are mandatory.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                          |
| `change_name.py`                   | MINIMAP2                           | Truncates transcript IDs to the first 4 `_` fields and prints every ID to stdout. Its output (`all_transcripts.fasta`) is never consumed.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                 |
| `parse_yaml.py`                    | FASTQC, KALLISTO_QUANT (yaml mode) | Prints all files under any key ending in `reads` of a SPAdes YAML. The shebang is on line 2, so it cannot be executed directly.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                           |
| `extract_unaligned_transcripts.py` | — (dead since 95728b0)             | Old "unaligned only" logic. Broken (no `SeqIO` import, uses pandas).                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                      |

## 8. Software / environment

- `-profile conda` puts `environment.yml` on all processes. The script-level `conda` directives in
  PROKKA (`bioconda::blast=2.9 bioconda::prokka`), SPADES (`spades=3.15.0`) and FASTQC (`fastqc=0.11.9`)
  take precedence over the config-level `process.conda`, so the pipeline builds 4 conda envs.
- `environment.yml`: python 3.9.4 (pinned), unpinned biopython/pysam/minimap2/mmseqs2/gffutils/
  transdecoder/kallisto/samtools, plus `anaconda::yaml` (libyaml, **not** PyYAML) and leftover
  `markdown`/`pymdown-extensions`/`pygments`. Channels include `defaults`.
- Container profiles: `process.container = 'metaGT:dev'` does not exist anywhere. Only SPADES/FASTQC
  set real biocontainers. Docker/Singularity runs fail for every local module.
- `nextflow.config` downloads nf-core institutional configs from GitHub on every launch.

## 9. History in one paragraph

The pipeline was generated from the 2021 nf-core template, apparently via a sibling lab project
"GraphAMR" (logo, base.config header). Daria Shafranskaya implemented it in 2021. Andrey Prjibelski
rewrote CDS extraction in Sep 2022 (gffutils + pool), and switched TransDecoder input from
"unaligned transcripts" to "transcripts not overlapping any covered CDS" (commit 95728b0). That commit
left `extract_unaligned_transcripts.py` dead and the `unaligned` names misleading. Mar 2023 commits
patched conda for Nextflow 22.10. No functional changes since.
