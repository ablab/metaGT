# ablab/metagt: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v2.0.0dev - [unreleased<!-- TODO nf-core: replace with date on release -->]

Re-implementation of metaGT v1.0.0 (the last v1 release; the paper's description matches the 2022-09-26 code, tag
`paper-2022`) on the [nf-core](https://nf-co.re/) template
(nf-core/tools 4.2.2). Requires Nextflow ≥ 25.10.4. Planned changes and the bug catalogue behind them are in
`.claude/docs/revamp-plan.md` and `.claude/docs/bugs.md`; every algorithmic change will be listed here.

### `Added`

- Pipeline skeleton from the nf-core template (nf-schema, nf-test, MultiQC, topic-channel versions,
  conda/docker/singularity profiles).
- Samplesheet input with `group`, `type`, paired reads or a provided `assembly` (+ `gff`), and `strandedness`, with
  cross-row validation before the run (issues #5, #6; v1 bugs B1–B8).
- Per-group co-assembly: all metagenome pairs → one metaSPAdes run, all metatranscriptome pairs → one rnaSPAdes run.
- Every metatranscriptome sample is quantified; merged `counts.tsv` / `tpm.tsv` per group (v1 quantified one sample, B2).
- Strandedness support: rnaSPAdes `--ss`, sense-only CDS coverage, single-strand ORF calling, salmon library type.
- Strandedness detection for `auto` (the default), as in nf-core/rnaseq: the first 1M pairs of each sample are mapped
  with salmon to the group's metagenome CDS in sense orientation, and the share of pairs on the sense strand decides
  `forward` / `reverse` / `unstranded` (`--stranded_threshold` 0.8, `--unstranded_threshold` 0.1). rnaSPAdes waits for
  the result, so stranded libraries are assembled and processed as stranded without being declared. On HumanGut
  (reverse-stranded) detection found 96.8% antisense pairs; stranded processing gave a 14% smaller catalogue (no
  antisense ORFs) and 25.4% vs 23.8% of reads mapped by salmon. Groups with a provided metatranscriptome assembly are
  not detected (`auto` = unstranded there). Results in `strandedness/` and MultiQC.
- Catalogue outputs: `catalogue.fna/.faa/.tsv` with provenance (label, contig, coverage, supporting transcripts,
  cluster members); extraction tables per transcript and per CDS; MultiQC table.
- Short partial CDS filter (O11): partial metagenome CDS (running off a contig end) shorter than `--min_partial_cds_len`
  (default 500 bp; 0 = off) are never selected, and with `--orf_short_partial` (default on) the transcript parts
  aligned to them go to ORF calling instead. Such genes are fragments on short contigs; on the simulations the filter
  keeps capture and Spearman at the unfiltered level and removes 8–19% of the unaligned entries and 22–30% of the
  misassemblies (`.claude/docs/benchmark-v2.md`, "Minimum length for partial CDS").

### `Changed`

Algorithmic changes against v1.0.0, each with its reason (see `.claude/docs/bugs.md`):

- **CDS orientation:** every catalogue CDS is in coding orientation. v1 stored minus-strand CDS reverse-complemented
  (C13; ~35–39% of v1 catalogues).
- **CDS coverage:** computed from the aligned blocks of primary/supplementary alignments, with correct boundaries
  and optional identity/MAPQ/length filters. v1 counted secondary alignments and alignment spans, with an off-by-one
  (C3). The rewrite also removes v1's per-CDS file reopening (P1: Rumen took weeks in v1, now seconds) and its
  multi-worker crash (P3).
- **Coverage threshold:** `--cds_min_coverage` 0.5 (the paper's value). v1.0.0 effectively used 0.25: its
  `--threshold` was never passed to the script (H1).
- **ORF calling:** only transcript sequence absent from the metagenome (soft-clipped tails, gaps, unaligned
  transcripts; ≥ 300 bp) goes to ORF calling, as the paper describes. v1 sent every "unused" transcript, which
  inflated its catalogue with ORFs from metagenome-aligned transcripts (H3; 5–30× more ORFs than the paper-era output).
  `--orf_metag_unexplained` restores the v1-like behaviour.
- **ORF caller:** TransDecoder.LongOrfs + Predict (best ORF per segment, `--single_best_only --no_refine_starts`) instead of
  LongOrfs only (C5). Start refinement is off: its start-codon PWM is trained on the longest ORFs, which in
  metagenome-absent segments are mostly 5'-partial, and with too few complete starts TransDecoder 5.7.1 crashes ("pwm
  length = 0"; seen on a Complex32 run).
- **Transcript alignment:** minimap2 `-x asm10 -s 40` instead of the default preset (noisy long reads) used by v1
  (O4). With the default scoring, transcripts of related strains or homologous genes aligned end to end to a contig
  (HumanGut: 38% of the alignments below 90% identity), so the contig's CDS replaced the transcript's own gene, and
  the aligned transcript part was not ORF-called. `asm10` (scoring for ~1% divergence) breaks such alignments;
  `-s 40` keeps the default's 40 bp minimum match, which the `asm` presets raise to ~200 bp (that lost the CDS
  supported only by short transcripts). Complex32: capture 63.88 → 64.05%, misassemblies 62 → 58, Spearman 0.676 →
  0.687; salmon mapping rate Rumen 34.9 → 35.7%, HumanGut 24.1 → 23.8% (`.claude/docs/benchmark-v2.md`,
  "Experiment O4").
- **Contig edges:** a transcript ORF that contains a metagenome gene truncated at a contig end, and is longer,
  replaces it.
- **Cluster representatives:** a metagenome CDS whenever the cluster contains one (v1: MMseqs2's choice).
- **Gene prediction:** pyrodigal (`-p meta`) instead of Prokka. Prokka failed on real metaSPAdes contig IDs (C1),
  stalled in `tbl2asn` on large assemblies (P4), and only CDS coordinates are needed. The genetic code chosen per
  contig (e.g. table 4) is kept for translation.
- **Quantification:** salmon (selective alignment, `--softclipOverhangs`) instead of kallisto (D11).
- **Assemblers:** SPAdes 4.3.0 (v1: 3.15.0, which no longer runs on Python ≥ 3.10).

### `Removed`

- Single-end input (metaSPAdes accepts one paired-end library; v2.0 follows that restriction).
- `--gff`, `--sam`, `--yaml`, `--threshold`, `--cluster_idy` (replaced by the samplesheet `gff` column,
  `--cds_min_coverage` and `--cluster_min_seq_id`). `--dna_reads`, `--rna_reads`, `--genome` and `--transcriptome`
  remain as shortcuts that build a one-group samplesheet; the read globs now need `{1,2}` and paired reads.

### `Fixed`

- Runs on Nextflow 25.10 and 26.10 (issues #7, #3; A1–A8).

### `Dependencies`

| Tool         | v1.0.0                   | v2.0.0   |
| ------------ | ------------------------ | -------- |
| SPAdes       | 3.15.0                   | 4.3.0    |
| Prokka       | 1.13 (unpinned)          | removed  |
| Pyrodigal    | -                        | 3.7.1    |
| minimap2     | unpinned                 | 2.30     |
| samtools     | unpinned                 | 1.23.1   |
| TransDecoder | unpinned (≥ 7 breaks v1) | 5.7.1    |
| MMseqs2      | unpinned                 | 20.ae60e |
| kallisto     | unpinned                 | removed  |
| salmon       | -                        | 2.11.0   |
| pysam        | unpinned                 | 0.24.1   |

### `Deprecated`
