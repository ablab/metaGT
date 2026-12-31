# metaGT v2 benchmark (first end-to-end runs)

v2 code `6726078` (dev, 2026-11-29), Nextflow 26.10.7, conda, defaults (`--cds_min_coverage 0.5`, no alignment
filters, TransDecoder, MMseqs2 0.9/0.8, salmon `--softclipOverhangs`). One metaG + one metaT sample per dataset,
as in the paper. Scored with `tests/github/evaluate_v2.py` (same protocol as [baseline-v1.md](baseline-v1.md):
capture = truth (TPM ≥ 1) covered ≥ 95% by one alignment, map-pb; misassemblies = our genomic definition, map-pb, gap
1 kb). Runs: `/abga/work/andreyp/ci_metagt/v2_runs/bench/<dataset>` (`eval.json`).

Per D21 these are a first comparison, not gates: thresholds are set with the maintainer later.

## v2.0.0 release numbers (CHANGELOG `Benchmark` table)

The tables below are the first v2 runs (code `6726078`/`d98fad5`); the release defaults changed since (O11 partial-CDS
filter, O4 `asm10 -s 40`, strandedness detection). The CHANGELOG table uses runs with the release defaults:

- Medium20, Complex32, HumanGut (`auto` → reverse): full-size test runs from scratch on `e7f65c7` (2026-12-31),
  `/abga/work/andreyp/ci_metagt/output/dev/{Medium20,Complex32,HumanGut_stranded}/eval.json`; identical to the
  baselines in `tests/github/configs/`.
- Simple7, Rumen: arm `mm_asm10s40_e1b6995` (`exp/mm_asm10s40_e1b6995/<dataset>/eval.json`), resumed from the benchmark
  assemblies and gene calls (the pipeline is deterministic, so this equals a run from scratch). Rumen is unstranded
  (salmon IU, strand bias 0.50), so detection gives the same results.
- CPU-hours: medians of the full-size test runs (Medium20, Complex32, HumanGut_stranded); Simple7 and Rumen from the
  first benchmark runs above (assemblies dominate and are unchanged).
- v1.0.0 = `baseline-v1.md` rows "v1 t=0.25" (v1 as released); paper = its "paper MetaGT" rows.

## Simulated datasets

| Dataset   | Run              | # seqs | # unaligned | Captured 95% | Misasm | Reverse-only | Spearman all / detected | metaG CDS / ORF / edge-ORF |
| --------- | ---------------- | ------ | ----------- | ------------ | ------ | ------------ | ----------------------- | -------------------------- |
| Simple7   | paper MetaGT     | 15,511 | 1,628       | 79.0         |        | 39.1%        |                         | 15,511 / 0 / –             |
| Simple7   | v1 t=0.5         | 15,733 | 1,669       | 79.4         | 0      | 38.6%        | 0.966 / 0.997           | 15,536 / 197 / –           |
| Simple7   | v2 rnaSPAdes 4.3 | 16,140 | 1,674       | 75.8         | 8      | –            | –                       |                            |
| Simple7   | **v2**           | 15,592 | 1,658       | **79.2**     | 0      | **0%**       | 0.966 / 0.997           | 15,577 / 6 / 9             |
| Medium20  | paper MetaGT     | 45,620 | 9,999       | 59.4         |        | 37.4%        |                         | 45,517 / 103 / –           |
| Medium20  | v1 t=0.5         | 49,875 | 11,180      | 61.1         | 17     | 35.0%        | 0.852 / 0.988           | 45,758 / 4,117 / –         |
| Medium20  | v2 rnaSPAdes 4.3 | 51,739 | 11,365      | 50.4         | 3      | –            | –                       |                            |
| Medium20  | **v2**           | 50,353 | 11,516      | **63.5**     | 27     | **0%**       | **0.927** / 0.990       | 46,811 / 1,100 / 2,442     |
| Complex32 | paper MetaGT     | 72,148 | 5,950       | 58.7         |        | 37.9%        |                         | 69,979 / 2,169 / –         |
| Complex32 | v1 t=0.5         | 83,911 | 8,484       | 61.3         | 41     | 34.2%        | 0.596 / 0.877           | 70,528 / 13,383 / –        |
| Complex32 | v2 rnaSPAdes 4.3 | 90,876 | 8,658       | 50.1         | 28     | –            | –                       |                            |
| Complex32 | **v2**           | 87,012 | 9,128       | **63.1**     | 78     | **0%**       | **0.675** / 0.883       | 76,221 / 4,779 / 6,012     |

Cost (CPU-hours from the trace, assemblies included; peak RSS): Simple7 4.9 h / 13.1 GB, Medium20 5.7 h / 11.2 GB,
Complex32 6.5 h / 11.2 GB. v1: 5.2 h, 8.7 h, 14+ h (Complex32 with cached assemblies).

Observations:

- **Antisense CDS are gone** (reverse-only 0% everywhere; v1 34–39%).
- **Capture:** v2 is at or above v1 at the paper's threshold (Simple7 79.2 vs 79.4; Medium20 63.5 vs 61.1;
  Complex32 63.1 vs 61.3), and above the paper everywhere.
- **Quantification:** salmon on the v2 catalogue is clearly better on the harder sets (Spearman all: Medium20
  0.927 vs 0.852, Complex32 0.675 vs 0.596); detected-only is unchanged.
- **rnaSPAdes 4.3** gives essentially the same transcripts as 3.15.0 (same counts ± a few, same capture).
- **Precision is not better than v1 yet.** #unaligned is slightly higher (Medium20 +336, Complex32 +644 vs v1 t=0.5)
  and well above the paper-era output.
  - Per label, Medium20 unaligned entries are 10,468 metaG CDS / 376 ORFs / 672 edge-ORFs; Complex32 6,962 / 901 /
    1,265. Most come from metaG CDS that do not match an expressed truth transcript (covered by transcripts of
    unexpressed or barely expressed genes, or truncated at contig ends).
  - The **contig-edge rule fires far more than expected** (Medium20 2,442, Complex32 6,012 entries). Those entries
    capture 1,412 / 2,759 truth transcripts, but 28% / 21% of them align to nothing. Worth an experiment: rule off, or
    a stricter version (e.g. require the extension to add ≥ X% to the CDS).
- **Misassemblies rise** (Medium20 27 vs 17, Complex32 78 vs 41) and are almost all **metaG CDS** (Medium20 27/27,
  Complex32 71/78). They come from the metagenome assembly (SPAdes 4.3 `--meta --only-assembler`, v1: 3.15.0) and/or
  gene calls across chimeric junctions, not from the extraction or ORF logic. Relevant to O8 (assembly options).

Candidate experiments before setting thresholds (map to open decisions): edge rule off/stricter; `--cds_min_coverage`
0.25 vs 0.5 (O3); alignment identity filter (O6, could reject CDS supported only by other-strain transcripts on
Complex32); metaSPAdes with error correction (O8).

## Real datasets

Code `d98fad5` (HumanGut and Rumen). Real data has no truth. Completeness = capture of the group's own predicted metaG CDS (pyrodigal);
quantification = salmon vs minimap2 + featureCounts on the same CDS, with **featureCounts strandedness matched to the
library type salmon used** (v1's baseline compared unstranded kallisto with unstranded featureCounts).

| Dataset  | Run          | # seqs  | metaG CDS / ORF / edge-ORF | Complete 95% (metaG CDS) | Reverse-only | ρ vs featureCounts (all / complete / partial CDS) |
| -------- | ------------ | ------- | -------------------------- | ------------------------ | ------------ | ------------------------------------------------- |
| HumanGut | v1 t=0.5     | 78,397  | 8,975 / 69,422 / –         | 21.9 (vs Prokka CDS)     | 4.1%         | 0.954 (unstranded, Prokka CDS)                    |
| HumanGut | v2 rnaSPAdes | 84,393  | –                          | 4.2                      | –            | –                                                 |
| HumanGut | **v2**       | 39,748  | 13,482 / 25,035 / 1,231    | 14.2                     | 0.01%        | 0.837 / **0.937** / 0.738 (ISR, -s 2)             |
| Rumen    | v1 t=0.5     | 168,284 | 77,572 / 90,712 / –        | 27.1 (vs Prokka CDS)     | 17.4%        | 0.986 (unstranded, Prokka CDS)                    |
| Rumen    | v2 rnaSPAdes | 330,337 | –                          | 9.2                      | –            | –                                                 |
| Rumen    | **v2**       | 147,703 | 94,145 / 45,770 / 7,788    | 18.8                     | 0.005%       | 0.936 / **0.977** / 0.795 (IU, unstranded)        |

"Complete 95%" uses different denominators: v1 against Prokka's closed-end CDS (HumanGut 40,619, Rumen 283,188), v2
against all pyrodigal CDS including partial ones (101,909 and 557,913), so the columns are not directly comparable.

Observations (HumanGut):

- The metaT library is **reverse-stranded** (salmon detects ISR; featureCounts assigns 26.7% unstranded vs 25.9% with
  `-s 2`). The benchmark ran with `strandedness` auto, which assembles and extracts unstranded and lets salmon detect
  the library. Run with `reverse`, assembly and ORF calling would also be strand-aware.
- The catalogue is **half the size of v1's** (39.7k vs 78.4k): far fewer ORFs (25k vs 69k), because only
  metaG-absent sequence is ORF-called (H3).
- **Partial metaG genes dominate.** pyrodigal predicts 101,909 CDS on the 80,080-contig metaSPAdes 4.3 assembly (77%
  of contigs < 500 bp); 80,065 of them (79%) are partial. Prokka in v1 ran prodigal with `-c` (closed ends: no genes
  running off contig edges), hence its 40,619 CDS.
  - Quantification agrees well on **complete** genes (ρ 0.937; 0.968 for complete genes ≥ 500 bp) and poorly on
    **partial** ones (0.738: short fragments on short contigs, where read pairs overhang the entry). The overall ρ of
    0.837 vs v1's 0.954 is mostly this, plus the strand mismatch in the old comparison.
  - The same partial genes drive the contig-edge rule (1,231 replacements here; 6,012 on Complex32).
  - → new open decision **O11**: pyrodigal closed ends (`-c`, as Prokka) vs partial genes (+ edge rule), or a minimum
    length for partial CDS.
- Cost: 2.3 CPU-hours, peak 6.0 GB (v1: 6.7 CPU-hours, of which COVERED_CDS 2 h 19 min).

Observations (Rumen):

- The metaT library is **unstranded** (salmon IU, strand bias 0.50), so featureCounts runs unstranded as in v1.
- Same pattern as HumanGut: pyrodigal calls 557,913 CDS (v1 Prokka: 283,188 closed-end CDS); 106,739 are selected
  and 94,145 metaG CDS stay after clustering. ρ vs featureCounts is **0.977 on complete genes** (57,365) and 0.795
  on partial ones (36,780); 0.936 overall vs v1's 0.986 on Prokka's complete genes.
- Catalogue 147.7k entries vs v1 168.3k: more metaG CDS (94k vs 78k), half the ORFs (46k vs 91k), plus 7,788 contig-edge
  replacements. featureCounts assigns 43.7% of metaT fragments to a metaG CDS (v1 with Prokka CDS: 26.7%).
- Reverse-only: 7 entries (v1: 17.4% of the catalogue).
- Cost: 14.2 CPU-hours, peak 13.6 GB; the two SPAdes runs are 1 h 06 min and 36 min wall on 8 threads, everything
  after assembly about 15 min in total (v1 needed the C1/P1 workarounds to finish at all: 15.5 CPU-hours without Prokka).
- So both real datasets point the same way: quantification of complete genes is close to v1 (0.977 vs 0.986 on
  Rumen; 0.937 vs 0.954 on HumanGut, where v1's figure is also unstranded vs an ISR library); partial genes are
  the gap → O11 experiment (pyrodigal `-c`) running.

## Experiment O11: partial genes vs pyrodigal closed ends (`-c`)

Code `9b759b0` (adds TransDecoder `--no_refine_starts`, see below), both arms resumed from the benchmark assemblies,
so the only difference is pyrodigal's `-c` (no genes running off contig edges; this also switches the contig-edge rule
off, since it only fires on partial genes). Runs: `/abga/work/andreyp/ci_metagt/v2_runs/exp/{default,closed}_9b759b0`.

| Dataset   | Arm     | # seqs  | # unaligned | Captured 95% | Misasm | Spearman (sims: all / detected; real: vs featureCounts all / complete / partial) | metaG CDS / ORF / edge-ORF |
| --------- | ------- | ------- | ----------- | ------------ | ------ | -------------------------------------------------------------------------------- | -------------------------- |
| Simple7   | default | 15,592  | 1,658       | 79.3         | 0      | 0.966 / 0.997                                                                    | 15,577 / 6 / 9             |
| Simple7   | `-c`    | 15,554  | 1,644       | 79.1         | 0      | 0.963 / 0.997                                                                    | 15,553 / 1 / 0             |
| Medium20  | default | 50,307  | 11,499      | **63.6**     | 27     | **0.927** / 0.990                                                                | 46,764 / 1,088 / 2,455     |
| Medium20  | `-c`    | 47,127  | **10,399**  | 59.8         | **18** | 0.832 / 0.988                                                                    | 46,010 / 1,117 / 0         |
| Complex32 | default | 86,671  | 9,067       | **63.9**     | 79     | **0.675** / 0.883                                                                | 75,875 / 4,655 / 6,141     |
| Complex32 | `-c`    | 76,199  | **7,017**   | 59.2         | **44** | 0.558 / 0.868                                                                    | 70,751 / 5,448 / 0         |
| HumanGut  | default | 39,742  | –           | 14.2 ‡       | –      | 0.836 / 0.936 / 0.736 (ISR)                                                      | 13,476 / 25,032 / 1,234    |
| HumanGut  | `-c`    | 35,722  | –           | 21.3 ‡       | –      | 0.957 / 0.957 / – (ISR)                                                          | 8,675 / 27,047 / 0         |
| Rumen     | default | 147,672 | –           | 18.8 ‡       | –      | 0.936 / 0.977 / 0.795 (IU)                                                       | 94,105 / 45,765 / 7,802    |
| Rumen     | `-c`    | 127,260 | –           | 27.1 ‡       | –      | 0.978 / 0.978 / – (IU)                                                           | 76,891 / 50,369 / 0        |

‡ vs the arm's own predicted CDS (default: 101,909 / 557,913 incl. partial; `-c`: 40,656 / 284,965 closed CDS, close to
v1 Prokka's 40,619 / 283,188), so only comparable to v1 within the `-c` arm (v1: 21.9 / 27.1).

Findings:

- **`-c` reproduces v1's real-data numbers**: ρ 0.957 (HumanGut, v1 0.954) and 0.978 (Rumen, v1 0.986), complete-gene
  capture 21.3 / 27.1 (v1 21.9 / 27.1). On complete genes both arms agree (Rumen 0.977 vs 0.978): the lower overall ρ
  of the default arm is only the partial genes entering the comparison, where featureCounts itself is a weak reference
  (short contigs, fragments overhanging the gene).
- **On the sims (truth available) partial genes help**: capture +3.8 / +4.7 pts and Spearman vs true counts 0.927 vs
  0.832 (Medium20), 0.675 vs 0.558 (Complex32); `-c` falls back to v1's quantification level (v1: 0.852 / 0.596).
  With `-c`, transcript parts over contig-edge genes are metaG-aligned but unexplained, so neither a CDS nor an ORF
  represents them.
- **Partial genes cost precision**: #unaligned −1,100 / −2,050 and misassemblies 27 → 18, 79 → 44 with `-c` (v1: 17 /
  41). Partial metaG CDS are ~10% (Medium20, 4,820) / 16% (Complex32, 13,991) of the catalogue but give 15/27 and
  42/79 misassemblies: a 0.3% misassembly rate vs 0.03–0.05% for complete CDS. The other default-arm misassemblies
  are complete CDS (12 / 29) and edge-ORFs (0 / 7).
- Options for O11: keep partial genes (best recall and quantification; the default now); `-c` (v1-like precision,
  loses ~4 pts capture and most of the salmon gain); or a minimum length / coverage requirement for partial CDS
  (untested; would target the short fragments that carry the misassemblies and the featureCounts disagreement).

**TransDecoder start refinement**: the first `-c` run on Complex32 crashed in TransDecoder.Predict (start-PWM training
on the 500 longest ORFs found only 5 complete starts: "pwm length = 0"). Fixed with `--no_refine_starts` (7dc6f97);
effect on the default arm is negligible (Medium20 capture 63.46 → 63.58, Complex32 63.14 → 63.86, Spearman unchanged
to 3 decimals). The main tables above are from the earlier code and remain representative.

### What partial CDS are and why they behave differently

Partial CDS are pyrodigal genes that run off a contig end (`partial` ≠ `00` in `genes/*.gff`, `extraction/*.cds.tsv`
and `catalogue/*.catalogue.tsv`; contig-orientation flags, see docs/output.md). Profile of the default arm
(`9b759b0`):

| Dataset   | Contigs < 1 kb | All CDS: complete / one end / both ends | Median contig (complete / one end / both) | CDS < 300 bp (complete / partial) | Catalogue metaG CDS partial | Unaligned to truth (complete / one end / both) |
| --------- | -------------- | --------------------------------------- | ----------------------------------------- | --------------------------------- | --------------------------- | ---------------------------------------------- |
| Simple7   | 50%            | 98.8 / 1.0 / 0.2%                       | 218 kb / 2.6 kb / 125 bp                  | 9% / 58–87%                       | 90 of 15.6k                 | 10.5 / 26.6 / 27.3%                            |
| Medium20  | 65%            | 81.6 / 12.5 / 5.8%                      | 121 kb / 1.5 kb / 276 bp                  | 11% / 48–60%                      | 4.8k of 46.8k (10%)         | 21.2 / 32.7 / 29.5%                            |
| Complex32 | 71%            | 68.8 / 20.0 / 11.2%                     | 50 kb / 1.2 kb / 268 bp                   | 13% / 51–63%                      | 14.0k of 75.9k (18%)        | 6.7 / 18.9 / 22.9%                             |
| HumanGut  | 90%            | 21.4 / 41.6 / 36.9%                     | 6.7 kb / 477 bp / 263 bp                  | 18% / 63–65%                      | 8.3k of 13.5k (62%)         | –                                              |
| Rumen     | 87%            | 32.7 / 38.0 / 29.4%                     | 13 kb / 576 bp / 258 bp                   | 17% / 62–65%                      | 36.7k of 94.1k (39%)        | –                                              |

- **Cause: assembly fragmentation.** Partial genes sit on short contigs: "both ends" genes are the whole contig
  (median ~260 bp, i.e. a gene fragment that metaSPAdes could not extend, typically at strain variation or
  low coverage). Their share tracks the fraction of short contigs: 1% on Simple7, 21–31% on the harder sims,
  67–79% on the real gut/rumen metagenomes. Missing start and missing stop are equally frequent.
- **Selection:** on the real data partial CDS are selected less often (9–15% vs 24–32% of complete), but there are
  so many that they are 39% (Rumen) to 62% (HumanGut) of the catalogue's metaG CDS.
- **Precision:** 19–33% of partial catalogue CDS do not align to any expressed truth transcript (complete: 7–21%).
  Misassembled partial entries are mostly "different genomes" on Medium20 (12/15) and split on Complex32 (17
  different genomes, 25 same-genome-distant): fragments joined across strains/repeats at contig ends.
- **Quantification vs featureCounts (real data)** is lower for partial genes **at every length** (Rumen 500–1000 bp:
  complete 0.969, one end 0.750, both ends 0.714; HumanGut similar), so length is not the whole story. It is not
  multi-mapping either (featureCounts with MAPQ ≥ 10 changes ρ by < 0.02). It is **fragments straddling the contig
  end**: the contigs are about as long as the library fragments, so many pairs have only one mate on the contig.
  featureCounts counts those half-pairs; requiring both mates (`-B -C`) drops HumanGut's both-ends ρ from 0.685 to
  0.480. salmon's effective length is only 15–45% of the entry length on partial genes (complete: 42–78%), and it
  gives near-zero counts to 1,429 partial Rumen genes where featureCounts has ≥ 5 pairs (complete: 213 of 57k).
  Neither method is right on such genes; on the sims, where truth is known, the catalogue with partial genes
  correlates better with the true counts (see the O11 table).
- Takeaway for O11: partial genes carry real signal (capture, true-count correlation) but are less precise and
  their counts are less reliable. A length/contig-size filter for partial CDS is the obvious middle ground to test;
  reporting could also expose start/stop presence per entry explicitly (e.g. gene-oriented columns), not only the
  prodigal flag.

### Minimum length for partial CDS (`--min_partial_cds_len`, `--orf_short_partial`)

Code `e1b6995`, resumed from the same assemblies as the O11 arms. A partial CDS (`partial` ≠ `00`) shorter than
`--min_partial_cds_len` is never selected (cds.tsv `selected` = `short_partial`); the contig-edge rule is unchanged.
With `--orf_short_partial` the transcript parts over such a CDS go to ORF calling (as metaG-absent segments do, ≥
`--min_unexplained_len`); without it they are left out. Arms: cut-off 300 or 500 bp, with/without `orf`. Runs:
`/abga/work/andreyp/ci_metagt/v2_runs/exp/{p300,p300orf,p500,p500orf}_e1b6995`.

| Dataset   | Arm     | # seqs  | # unaligned | Captured 95% | Misasm | Spearman (sims: all / detected; real: vs featureCounts all / complete / partial) | metaG CDS / ORF / edge-ORF |
| --------- | ------- | ------- | ----------- | ------------ | ------ | -------------------------------------------------------------------------------- | -------------------------- |
| Simple7   | default | 15,592  | 1,658       | 79.3         | 0      | 0.966 / 0.997                                                                    | 15,577 / 6 / 9             |
| Simple7   | p300    | 15,565  | 1,645       | 79.3         | 0      | 0.966 / 0.997                                                                    | 15,550 / 10 / 5            |
| Simple7   | p300orf | 15,566  | 1,645       | 79.3         | 0      | 0.966 / 0.997                                                                    | 15,550 / 11 / 5            |
| Simple7   | p500    | 15,541  | 1,638       | 79.2         | 0      | 0.965 / 0.997                                                                    | 15,525 / 13 / 3            |
| Simple7   | p500orf | 15,561  | 1,645       | 79.3         | 1      | 0.966 / 0.997                                                                    | 15,525 / 33 / 3            |
| Medium20  | default | 50,307  | 11,499      | 63.6         | 27     | 0.927 / 0.990                                                                    | 46,764 / 1,088 / 2,455     |
| Medium20  | `-c`    | 47,127  | 10,399      | 59.8         | 18     | 0.832 / 0.988                                                                    | 46,010 / 1,117 / 0         |
| Medium20  | p300    | 48,280  | 10,839      | 63.6         | 22     | 0.923 / 0.990                                                                    | 44,737 / 2,059 / 1,484     |
| Medium20  | p300orf | 48,418  | 10,881      | 63.6         | 22     | 0.925 / 0.990                                                                    | 44,737 / 2,197 / 1,484     |
| Medium20  | p500    | 47,104  | 10,476      | 63.5         | 19     | 0.918 / 0.990                                                                    | 43,561 / 2,760 / 783       |
| Medium20  | p500orf | 47,582  | 10,617      | 63.7         | 19     | 0.925 / 0.990                                                                    | 43,561 / 3,238 / 783       |
| Complex32 | default | 86,671  | 9,067       | 63.9         | 79     | 0.675 / 0.883                                                                    | 75,875 / 4,655 / 6,141     |
| Complex32 | `-c`    | 76,199  | 7,017       | 59.2         | 44     | 0.558 / 0.868                                                                    | 70,751 / 5,448 / 0         |
| Complex32 | p300    | 80,717  | 7,691       | 63.8         | 67     | 0.673 / 0.882                                                                    | 69,921 / 7,429 / 3,367     |
| Complex32 | p300orf | 81,154  | 7,784       | 63.9         | 67     | 0.675 / 0.882                                                                    | 69,921 / 7,866 / 3,367     |
| Complex32 | p500    | 77,396  | 7,014       | 63.7         | 62     | 0.669 / 0.880                                                                    | 66,597 / 9,243 / 1,556     |
| Complex32 | p500orf | 78,867  | 7,323       | 63.9         | 62     | 0.676 / 0.882                                                                    | 66,597 / 10,714 / 1,556    |
| HumanGut  | default | 39,742  | –           | 14.2 ‡       | –      | 0.836 / 0.936 / 0.736 (ISR)                                                      | 13,476 / 25,032 / 1,234    |
| HumanGut  | `-c`    | 35,722  | –           | 21.3 ‡       | –      | 0.957 / 0.957 / – (ISR)                                                          | 8,675 / 27,047 / 0         |
| HumanGut  | p300    | 35,363  | –           | 10.0 ‡       | –      | 0.874 / 0.935 / 0.765 (ISR)                                                      | 9,097 / 25,698 / 568       |
| HumanGut  | p300orf | 36,935  | –           | 10.1 ‡       | –      | 0.874 / 0.935 / 0.765 (ISR)                                                      | 9,096 / 27,269 / 570       |
| HumanGut  | p500    | 33,155  | –           | 7.9 ‡        | –      | 0.904 / 0.933 / 0.795 (ISR)                                                      | 6,886 / 26,034 / 235       |
| HumanGut  | p500orf | 36,015  | –           | 8.0 ‡        | –      | 0.904 / 0.934 / 0.797 (ISR)                                                      | 6,886 / 28,894 / 235       |
| Rumen     | default | 147,672 | –           | 18.8 ‡       | –      | 0.936 / 0.977 / 0.795 (IU)                                                       | 94,105 / 45,765 / 7,802    |
| Rumen     | `-c`    | 127,260 | –           | 27.1 ‡       | –      | 0.978 / 0.978 / – (IU)                                                           | 76,891 / 50,369 / 0        |
| Rumen     | p300    | 129,123 | –           | 15.5 ‡       | –      | 0.951 / 0.977 / 0.811 (IU)                                                       | 75,555 / 49,134 / 4,434    |
| Rumen     | p300orf | 130,471 | –           | 15.7 ‡       | –      | 0.951 / 0.977 / 0.811 (IU)                                                       | 75,555 / 50,482 / 4,434    |
| Rumen     | p500    | 119,758 | –           | 13.9 ‡       | –      | 0.959 / 0.977 / 0.794 (IU)                                                       | 66,179 / 51,173 / 2,406    |
| Rumen     | p500orf | 123,582 | –           | 14.2 ‡       | –      | 0.959 / 0.977 / 0.794 (IU)                                                       | 66,179 / 54,997 / 2,406    |

‡ Capture of all predicted CDS of the default gene calls, partial ones included, so it necessarily drops when short
partial CDS are no longer catalogue entries; not a quality measure here.

Short partial CDS removed from selection: Medium20 4,482 / 6,893 (300 / 500 bp), Complex32 12,004 / 18,320,
HumanGut 9,758 / 14,923, Rumen 29,008 / 45,422. Partial metaG CDS left in the catalogue: Medium20 4,820 → 2,793 →
1,617, Complex32 13,991 → 8,037 → 4,712.

Findings:

- **Sims: precision gain at no recall cost.** Capture stays within 0.1 pt of the default (63.5–63.7 vs 63.6; 63.7–63.9
  vs 63.9). #unaligned drops by 620–1,020 (Medium20) and 1,280–2,050 (Complex32); p500 reaches the `-c` level on
  Complex32 (7,014 vs 7,017) with 4.5 pts more capture. Misassemblies 27 → 22 / 19 and 79 → 67 / 62 (`-c`: 18 / 44).
- **The `orf` variant keeps the quantification**: without it the transcript parts over a dropped CDS are not
  represented and all-transcript Spearman slips (Medium20 0.927 → 0.918 at 500 bp); with it Spearman is back to the
  default (0.925 / 0.676) for 0.3–2% more entries. Few transcripts gain an ORF-calling segment (Medium20 513, Complex32
  1,598 at 500 bp) because the released parts are short and rarely reach `--min_unexplained_len`; most edge
  transcripts already go to ORF calling via the contig-edge rule, and their ORFs move from `metaT_ORF_extends_metaG`
  to `metaT_ORF` when the partial CDS is dropped (ORF + edge-ORF totals unchanged).
- **Misassemblies are not concentrated in short partial CDS.** p500 removes 66% of the partial catalogue CDS and about
  half of their misassemblies (Medium20 15 → 7, Complex32 42 → 25; complete CDS unchanged 12 / 29). The rate on the
  remaining long partial CDS is 0.4–0.5%, so chimeric contig ends are not specifically short; a length cut-off cannot
  reach `-c`'s misassembly count without dropping most partial genes.
- **Real data:** ρ vs featureCounts rises with the cut-off (HumanGut 0.836 → 0.874 → 0.904, Rumen 0.936 → 0.951 →
  0.959; `-c` 0.957 / 0.978) because short partial genes, the least reliable for both methods, leave the comparison;
  complete-gene ρ is unchanged. The catalogue loses 9–19% of its entries, mostly short partial CDS whose transcript parts
  are not replaced (metaT ORF + edge-ORF entries grow by at most 7–11%, orf variant at 500 bp).
- Candidate for O11: `--min_partial_cds_len 500 --orf_short_partial` (sim capture and Spearman at the default level,
  #unaligned −8% / −19%, misassemblies −30% / −22%). Adopted as the default (2026-12-16); other
  cut-offs (e.g. 1,000 bp) or a contig-length criterion are untested.

## Experiment O4: minimap2 preset for transcripts → contigs

Code `e1b6995` with the release defaults (arm p500orf = baseline), all arms resumed from the benchmark assemblies and
gene calls, so only MINIMAP2_ALIGN (or, for the filter arm, EXTRACT) and later steps rerun. Runs:
`/abga/work/andreyp/ci_metagt/v2_runs/exp/{p500orf,mm_asm5,mm_asm10,mm_asm20,mm_asm20s40,mm_asm10s40,mm_id95}_e1b6995`
(arm configs `exp/mm_*.config`). `-Y --MD` (reporting only) in every arm.

Why the preset matters in v2: the alignment blocks are the CDS coverage (a CDS is selected at ≥ 50%), and transcript
parts that align to the metagenome but are not inside a selected CDS are not ORF-called. v1's default preset (noisy
long reads: match 2, mismatch 4, gap 4+2k / 24+1k, min DP score 80 = 40 matched bases) aligns transcripts end to end to
related-strain or homologous contigs. The `asm` presets score for assembly-vs-assembly divergence (asm5/10/20: ~0.1 /
1 / 5%), match 1 and min DP score 200, i.e. ~200 matched bases.

| Arm                     | Complex32 capture95 / misasm / ρ all / ρ det / counts on truth | Medium20 capture95 / misasm / ρ all | HumanGut metaG CDS / ORF / salmon mapped | Rumen metaG CDS / ORF / salmon mapped |
| ----------------------- | -------------------------------------------------------------- | ----------------------------------- | ---------------------------------------- | ------------------------------------- |
| default (v1 preset)     | 63.88 / 62 / 0.676 / 0.882 / 96.5%                             | 63.67 / 19 / 0.925                  | 6,886 / 28,894 / 24.1%                   | 66,179 / 54,997 / 34.9%               |
| `asm5`                  | 63.23 / 59 / 0.690 / 0.886 / 95.9%                             |                                     | 3,192 / 35,827 / 22.6%                   | 61,821 / 65,861 / 35.6%               |
| `asm10`                 | 63.49 / 58 / 0.686 / 0.884 / 96.1%                             |                                     | 3,427 / 35,684 / 23.0%                   | 62,597 / 64,668 / 35.6%               |
| `asm20`                 | 63.48 / 59 / 0.681 / 0.882 / 96.1%                             |                                     | 3,577 / 35,389 / 23.0%                   | 63,185 / 62,427 / 35.4%               |
| `asm20 -s 40`           | 63.98 / 59 / 0.683 / 0.883 / 96.3%                             |                                     | 5,651 / 29,767 / 23.8%                   | 65,690 / 58,650 / 35.5%               |
| **`asm10 -s 40`**       | 64.05 / 58 / 0.687 / 0.884 / 96.3%                             | 63.65 / 18 / 0.926                  | 5,256 / 30,335 / 23.8%                   | 65,359 / 61,148 / 35.7%               |
| default + identity 0.95 | **64.58 / 49 / 0.699 / 0.888 / 97.2%**                         |                                     | 1,656 / 35,630 / 21.9%                   | 63,090 / 64,968 / 35.7%               |

Simple7 (`asm10 -s 40` vs default): identical within 0.01 pt (capture 79.24 / 79.25, ρ 0.966, 1 misassembly).
On real data completeness and ρ vs featureCounts are measured against the metagenome CDS themselves, so they reward
selecting homologous CDS by construction; the salmon mapping rate is the only neutral signal (and grows with catalogue
size).

Findings:

- **The default preset selects homologs on real data.** Selected CDS by the identity of their best supporting
  alignment: HumanGut 43.6% below 90% (3,101 of 7,115), Rumen 1.3%, Complex32 3.3%. Counting mismatches only (indels
  ignored), 2,051 of the 3,101 HumanGut CDS are still below 90%: divergent homologs, not indel-bridged copies. They
  hold 8.4% of HumanGut's salmon reads (the indel-only ones 4.6%).
- **Plain `asm` presets lose short alignments.** They drop the CDS that reach 50% only through short transcripts:
  `asm20` loses 1,178 (HumanGut) / 2,550 (Rumen) selected CDS whose support is ≥ 99% identity, most with a best
  alignment under 200 bp. `-s 40` (40 matched bases, as in the default) brings this to 353–486 on HumanGut, and the CDS
  lost are then mostly those with < 90% support (889 of 1,346 for `asm20 -s 40`). HumanGut alignments below 90%
  identity: 38.5% (default) → 22.0% (`asm20 -s 40`) → 18.2% (`asm10 -s 40`).
- **The identity filter (0.95) is the best arm on the simulation but too blunt on HumanGut**: it counts indels, and a
  CDS often reaches 50% partly through low-identity alignments, so it keeps only 1,647 of the 3,280 HumanGut CDS whose
  best support is ≥ 95% and none of the indel-only ones (−2.2 pt salmon mapping).
- **Decision (2026-12-30): `-x asm10 -s 40`.** Complex32 better on every truth metric (capture +0.2 pt, misassemblies
  62 → 58, ρ +0.011), Medium20 and Simple7 unchanged, Rumen mapping +0.8 pt, HumanGut −0.3 pt. Untested: a
  mismatch-only identity filter, alone or on top of `asm10 -s 40` (v2.x).

## Stranded mode on HumanGut (first real-data run)

HumanGut's metatranscriptome library is reverse-stranded (salmon `-l A` detects ISR; 86% of the compatible fragments
ISR), but the default `strandedness=auto` assembles and extracts it unstranded. Run with `strandedness=reverse`
(`tests/github/configs/HumanGut_stranded.yaml`, release defaults, code `46031a1`, from scratch,
`/abga/work/andreyp/ci_metagt/v2_runs/exp/fulltest_local/HumanGut_stranded`): rnaSPAdes `--ss rf`, sense-only CDS
coverage, single-strand ORF calling, salmon `-l ISR`.

| HumanGut         | Entries | metaG CDS / ORF / edge-ORF | CDS covered / selected | Unaligned | Completeness | ρ vs featureCounts all / complete | salmon mapped |
| ---------------- | ------- | -------------------------- | ---------------------- | --------- | ------------ | --------------------------------- | ------------- |
| `auto` (default) | 35,793  | 5,256 / 30,335 / 202       | 29,437 / 5,456         | 24,222    | 6.47         | 0.905 / 0.936                     | 23.8%         |
| `reverse`        | 30,868  | 4,971 / 25,714 / 183       | 27,301 / 5,155         | 20,473    | 6.12         | 0.888 / 0.927                     | **25.4%**     |

The stranded run has 14% fewer entries (single-strand ORF calling drops antisense ORFs) yet salmon maps 1.6 pt more
reads; likely because with a stranded library type reads only count towards entries in their sense, and unstranded
ORF calling picks the antisense frame for some transcripts (not checked). CDS selection loses 5% (sense-only
coverage). At the time metaGT's `auto` did not detect strandedness before assembly (it ran unstranded; only salmon
detected the library type), unlike nf-core/rnaseq's `auto`. **Since 2026-12-31 `auto` is detected** before rnaSPAdes
(salmon on the first 1M pairs against the metagenome CDS): HumanGut 3.2% sense of 95,298 pairs -> reverse, so the
`reverse` row above is what `auto` now gives; Medium20 50.0% -> unstranded (results unchanged).
