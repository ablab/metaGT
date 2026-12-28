# metaGT — test and benchmark data

The datasets of the 2022 paper (Shafranskaya et al., _Front. Microbiol._, doi:10.3389/fmicb.2022.981458, PMC9651917):
three simulated communities and three real datasets. Surveyed 2026-11-27.

| Paper name                | Kind                                           | Public source                                | Lab copy (`/abga`)                                             |
| ------------------------- | ---------------------------------------------- | -------------------------------------------- | -------------------------------------------------------------- |
| Simple7                   | simulated                                      | Zenodo 10.5281/zenodo.7152149 (`base7_*`)    | metaG `base7`, metaT `Base7_2`                                 |
| Medium20                  | simulated                                      | Zenodo (`medium20_*`)                        | metaG `base20`, metaT `Base20_2`                               |
| Complex32                 | simulated                                      | Zenodo (`complex32_*`)                       | metaG `complex35`, metaT `Complex35` (refs dir has 32 genomes) |
| Mock16                    | real, synthetic community (Ternus et al. 2021) | SRA SRR10175826 (metaG), SRR10175815 (metaT) | `ci_metagt/data/real/Mock16` (dropped, D12)                    |
| HumanGut                  | real, HMP2 (Lloyd-Price et al. 2019)           | SRA SRR5947833 (metaG), SRR5947907 (metaT)   | `ci_metagt/data/real/HumanGut`                                 |
| Rumen (paper: "SnailGut") | real, bovine rumen (PRJNA448333)               | SRA SRR8397925 (metaG), SRR8416101 (metaT)   | `ci_metagt/data/real/Rumen`                                    |

## Simulated data

### Public copy: Zenodo 10.5281/zenodo.7152149 (not downloaded; maintainer confirms identical to the lab copy)

"Simulated data for MetaGT publication", v1, 2022-10-06, CC-BY 4.0, 8.2 GB, 15 files:
`{base7,medium20,complex32}.references.zip` (7.8 / 27.1 / 45.5 MB) plus metaG and metaT paired Illumina FASTQ for each
(metaG 0.26–0.46 GB per mate, metaT ~1.0 GB per mate). The md5 checksums are listed on the record page.
Zenodo answers plain `curl` with 403 (anti-bot). Use a browser, `zenodo_get`, or a polite UA plus retries.
**Contents of `references.zip` not yet inspected** (presumably genomes + GFF ± expression truth).

### Lab copy: richer than Zenodo

- metaG: `/abga/work/andreyp/data/meta/metaG/simulation/{base7,base20,complex35}`: Illumina R1/R2 (uncompressed),
  **ONT** (full/med/small), `refs/*.fna` + `*.gff` (RefSeq), `nanosim.abundances.tsv`, `*.chr.tsv`.
  Read names encode the source replicon (`@NC_000913.3_0_0_1`).
- metaT: `/abga/work/andreyp/data/meta/metaT/simualtion/` (sic). LRGASP simulation pipeline (RSEM Illumina,
  IsoSeqSim PacBio, Trans-NanoSim ONT). Original reference dirs under `/Bmo/prjbel/...` are **gone**.

| Set        | Pairs with metaG             | Transcripts | Expressed (TPM ≥ 1) | Illumina     | Long reads  | Notes                                                                       |
| ---------- | ---------------------------- | ----------- | ------------------- | ------------ | ----------- | --------------------------------------------------------------------------- |
| Base7_2    | base7                        | 19,601      | 17,029              | 2×1.0 GB gz  | ONT         | `expressed_transcripts.fasta` present                                       |
| Base7_mut  | base7                        | 19,601      | 17,141              | 10M pairs gz | ONT, PacBio | from **mutated** genomes: tests RNA-vs-genome variant handling (bugs.md H2) |
| Base20_2   | base20                       | 66,940      | 49,245              | 10M pairs gz | ONT, PacBio |                                                                             |
| Base20_mut | base20                       | —           | —                   | gz           | ONT, PacBio | mutated; no rsem_data                                                       |
| Complex35  | complex35                    | 112,890     | 96,155              | 16M pairs    | ONT, PacBio |                                                                             |
| Complex26  | complex35 (26-genome subset) | 90,058      | 84,521              | 12M pairs    | ONT, PacBio | metaT covers only part of the community                                     |
| Base26     | refs_complex_26              | 90,058      | 41,524              | 8M pairs     | —           |                                                                             |

- A simulated "transcript" is **one RefSeq gene, exactly its CDS** (`>gene-b0002 CDS=1-2463`): no UTRs, no operons.
  About 95% of IDs match `ID=gene-…` in the metaG GFFs.
- Truth: `rsem_data/RSEM.counts.tsv` = simulator **input** TPM (`expected_count` is 0).
  `Illumina.simulated.sim.isoforms.results` = RSEM's simulated counts (Base20_2, Base7_mut, Base20_mut, Complex26 only).
  Read names `@<rid>_<dir>_<sid>_<pos>_<ins>/1`, where `sid` is the 1-based index into `rsem_data/RSEM.reference.ti`
  (0 = noise). Counts can be rebuilt from read names for every set.
- Paper's analysis outputs: `/abga/work/andreyp/data/meta/metaT/metaGT_analysis/{base7,base20,complex35}`
  (`count_stats.py` uses 97.5%; the paper text says 95%). minimap2 preset experiment: `…/metaT/gene_cov/`.
  InterProScan runs, including "mock" and an unrelated "salmon_gut" set: `…/metaT/interpro/`.

## Real data (SRA; checked via ENA/NCBI 2026-11-27)

| Paper name | Run         | Type  | Platform   | Spots       | Layout as deposited                                                                                    |
| ---------- | ----------- | ----- | ---------- | ----------- | ------------------------------------------------------------------------------------------------------ |
| Mock16     | SRR10175826 | metaG | MiSeq      | 14.5M       | labelled PAIRED, but **`spots_with_mates=0`, 75 bp/spot, one FASTQ**: effectively **single-end 75 bp** |
| Mock16     | SRR10175815 | metaT | MiSeq      | 11.3M       | same: effectively single-end ~74 bp                                                                    |
| HumanGut   | SRR5947833  | metaG | HiSeq 2000 | 3.5M pairs  | paired, ~2×97 bp (HMP2 subject M2021C3, MGX)                                                           |
| HumanGut   | SRR5947907  | metaT | HiSeq 2000 | 8.7M pairs  | paired, ~2×91 bp (same subject, MTX)                                                                   |
| Rumen      | SRR8397925  | metaG | HiSeq 2000 | 34.1M pairs | paired 2×100 bp                                                                                        |
| Rumen      | SRR8416101  | metaT | HiSeq 2500 | 23.0M pairs | paired 2×125 bp, mRNA-enriched                                                                         |

Paper Table 1 lists Mock16 as 6.3M DNA / 7.2M RNA reads. The SRA numbers differ, so the paper probably
used subsets or filtered reads (to confirm). HumanGut 6.8M/8.7M ≈ SRA (pairs vs spots). Rumen ("SnailGut" in the paper) 34M/23M = SRA exactly.

✔ **Resolved, "SnailGut" is rumen** (maintainer, 2026-11-27: the SRA IDs are right). SRR8397925/SRR8416101 belong to **PRJNA448333, "Rumen microbiomes and their
associations with feed efficiency in various beef cattle breeds"** (ENA sample: "bovine gut metagenome").
The paper calls them a deep-sea hydrothermal-vent snail gut (Yang et al. 2022). Read counts match Table 1 exactly,
so either the dataset label in the paper is wrong or the accessions in the data-availability statement are.
The snail study's own data appears to be in another BioProject (ENA shows e.g. PRJNA764822, scaly-foot snail endosymbiont
metaT). We call it **Rumen**. The paper's label (and its Yang et al. 2022 citation for this dataset) is wrong.

**Mock16 is dropped from the v2 benchmarks** (plan D12, 2026-11-29). It is effectively single-end, and v2.0 accepts paired-end
reads only (D15, following metaSPAdes). The maintainer will pick a replacement mock (plan O10). The Mock16 notes below
are kept for reference.

Mock16 truth: the paper used "the entire reference set" (16 isolate genomes, Ternus et al. 2021) because true
expression is unknown. Reference genomes: see "Mock16 references" below.
`/abga/work/andreyp/data/reference/meta/{HMP_Mock,JGI_Mock}` are different mocks.

## Paper's evaluation protocol (reproduced in `tests/github/`)

- **Captured transcripts**: minimap2 assembled → expressed reference transcripts (TPM ≥ 1). A reference is captured
  when ≥ **95%** of its length is covered by a **single** alignment. Also count unaligned sequences.
- **Misassemblies**: rnaQUAST, and a genomic check (assembled → reference genomes with minimap2; misassembled if
  parts hit different genomes or the same genome ≥ 1 kbp apart).
- **Real data completeness**: map transcripts to CDS predicted on metaG contigs; per CDS, the fraction captured
  by a single alignment.
- **Quantification (Rumen; "SnailGut" in the paper)**: Spearman vs the original study's Prodigal + Salmon counts and vs
  Prodigal + minimap2 + featureCounts (paper: ρ > 0.98).

### Evaluator validation (2026-11-28)

`tests/github/metagt_eval.py capture` (minimap2 `-ax map-pb` to expressed transcripts, ≥ 95% single-alignment coverage),
run on the paper-era SAMs in `metaGT_analysis/`, **reproduces Table 2 exactly**: Simple7 16,132/1,670/75.8% and
15,511/1,628/79.0%; Medium20 51,736/11,360/50.4% and 45,620/9,999/59.4%; Complex32 90,883/8,656/50.0% (paper 50.1)
and 72,148/5,950/58.7%. The paper-era assemblies were rebuilt from those SAMs into `/abga/work/andreyp/ci_metagt/paper_assemblies/`.
The **genomic misassembly** numbers could **not** be reproduced: our definition gives Simple7 rnaSPAdes 8 / MetaGT 0 with
map-pb (paper: 7 / 5) and 2 / 0 with asm20. The paper's exact procedure is unknown, so we report it with our
definition and do not compare against Table 2.
Input read counts on `/abga` match Table 1 exactly: Simple7 5.00M/10M, Medium20 5.77M/10M, Complex32 7.30M/10M pairs.

### Mock16 references (found 2026-11-28)

`metaT/interpro/mock.expressed_transcripts_rep_seq.fasta` is **not** a nucleotide truth set. It holds 24,507 **protein**
sequences (Prodigal translations made for InterProScan), an unexplained subset (only 15 _C. difficile_ and 94 _L. gasseri_
entries). Its headers (`lcl|<acc>_cds_<protein>_<n>`) identify the 16 genomes, though. They resolve to these assemblies
(several are proxy strains of the Ternus et al. isolates): C. matruchotii ATCC 14266, S. epidermidis ATCC 12228,
L. gasseri ATCC 33323, E. coli W, S. pyogenes ATCC 19615, K. pneumoniae AR_0139, E. hormaechei AR_0365, P. aeruginosa
AR_0230, K. aerogenes AR_0161, S. aureus AR_0219, C. acnes FDAARGOS_503, M. luteus ATCC 4698, B. linens ATCC 9172,
E. faecium E8927, C. difficile 1470, A. baumannii R7.
Downloaded to `/abga/work/andreyp/ci_metagt/data/refs/Mock16/`: genomes + GFF (GCA; `mock16_assemblies.tsv`) and the
**truth set as the paper describes it ("entire reference set")**: `mock16.all_cds.fna`, 58,602 CDS from NCBI
`cds_from_genomic` (GCA for 14 genomes, GCF for C. difficile and E. faecium, whose CDS IDs are RefSeq). Same naming as the
old file; 22,316 of its 24,421 distinct IDs (91%) are in the new set (the rest are presumably annotation-version differences). The paper-era Mock16 assemblies were **not** found, so the Mock16 row of Table 2
cannot be re-checked.
Real reads are under `/abga/work/andreyp/ci_metagt/data/real/{Mock16,HumanGut,Rumen}/` (ENA, md5-checked).

### Paper Table 2 (targets for v2 to match or beat)

| Dataset   | Tool               | # seqs | # unaligned | Captured % | Misasm rnaQUAST | Misasm genomic |
| --------- | ------------------ | ------ | ----------- | ---------- | --------------- | -------------- |
| Simple7   | rnaSPAdes          | 16,132 | 1,670       | 75.8       | 0               | 7              |
|           | MetaGT             | 15,511 | 1,628       | **79.0**   | 0               | 5              |
| Medium20  | rnaSPAdes          | 51,736 | 11,360      | 50.4       | 0               | 2              |
|           | MetaGT             | 45,620 | 9,999       | **59.4**   | 0               | 7              |
| Complex32 | rnaSPAdes          | 90,883 | 8,656       | 50.1       | 2               | 5              |
|           | MetaGT             | 72,148 | 5,950       | **58.7**   | 0               | 18             |
| Mock16    | rnaSPAdes          | 18,916 | 2,077       | 4.2        | 118             | 194            |
|           | MetaGT             | 6,364  | 462         | **9.3**    | 0               | 1              |
|           | MetaGT + reference | 13,711 | 544         | 9.6        | 4               | 20             |

## How the data feeds the plan

| Use                                                | Dataset                                                                                                                                                                                                                                                                                                                 |
| -------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| **CI test profile** (≤ 10 MB, hosted per the plan) | Subset of lab **base7/Base7_2** (= Zenodo Simple7, cite it for provenance): 1–2 small replicons, reads selected by name, ~20–30× metaG, two metaT samples (S2 with per-gene skew), plus a second group from another replicon window. Built: `tests/data/make_ci_subset.py` → `assets/test/` (5.7 MB; one group so far). |
| Baseline (old code) and v2 benchmark               | Simple7, Medium20, Complex32 (Table 2 metrics); HumanGut, Rumen (completeness, quantification)                                                                                                                                                                                                                          |
| RNA-vs-genome variant handling (H2)                | Base7_mut, Base20_mut (lab only)                                                                                                                                                                                                                                                                                        |
| Partial community overlap                          | Complex26 (lab only)                                                                                                                                                                                                                                                                                                    |
| Quantification sanity on real data                 | HumanGut, Rumen                                                                                                                                                                                                                                                                                                         |
| Operon/UTR realism (C2, C6)                        | real sets only (HumanGut, Rumen, replacement mock). The simulations are CDS-only.                                                                                                                                                                                                                                       |
| Long reads / hybrid (issue #1, later)              | ONT/PacBio of the lab sims                                                                                                                                                                                                                                                                                              |
| minimap2 preset (C9)                               | `metaT/gene_cov/minimap/*.sam`                                                                                                                                                                                                                                                                                          |
