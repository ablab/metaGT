# metaGT v1 baseline (Phase 0)

v1.0.0 (tag) run with `tests/baseline_v1/` (Nextflow 25.04.4, conda), scored with `tests/github/metagt_eval.py`
via `evaluate_v1.py`. Raw JSON: `/abga/work/andreyp/ci_metagt/baseline_v1/runs/<dataset>/eval_t<threshold>.json`.

**Overrides needed to run v1 at all** (each is a bug in bugs.md): TransDecoder 5.5.0 (E1), kallisto 0.51.1 (E3),
SPAdes 3.15.0 + Python 3.9 (E7), Prokka 1.14.6 / BLAST 2.16 instead of Prokka 1.13 / BLAST 2.9 (E8), FastQC errors
ignored (B9), COVERED_CDS single worker (D3). The only code patch wires v1's unused `treshhold` variable so 0.5 can be
tested. At 0.25 the code is identical to v1.

Metrics: captured = truth transcripts (TPM ≥ 1) covered ≥ 95% by a single alignment (`minimap2 -ax map-pb`, the paper's
protocol; it reproduces paper Table 2 on the paper-era SAMs). Misassemblies use our genomic definition (map-pb), not
comparable to Table 2. Reverse-only = catalogue sequences that translate cleanly only on the reverse strand (C13).
kallisto Spearman = per-truth-transcript estimated vs true read counts (truth from RSEM read names). Two values are
given. "All" includes every truth transcript, with 0 when no catalogue entry matches it, so it mixes capture and
quantification. "Detected" includes only truth transcripts with a non-zero estimate, i.e. quantification accuracy alone.

## Simulated datasets

| Dataset   | Run                   | # seqs | # unaligned | Captured 95% | No-extra 95% | Misasm | Reverse-only | kallisto Spearman all / detected | metaG CDS / TD ORFs |
| --------- | --------------------- | ------ | ----------- | ------------ | ------------ | ------ | ------------ | -------------------------------- | ------------------- |
| Simple7   | paper rnaSPAdes       | 16,132 | 1,670       | 75.8         |              |        |              |                                  |                     |
| Simple7   | paper MetaGT          | 15,511 | 1,628       | 79.0         | 75.2         |        | 39.1%        |                                  | 15,511 / 0          |
| Simple7   | v1 rnaSPAdes (3.15.0) | 16,132 | 1,670       | 75.8         | 75.1         | 8      | –            | –                                |                     |
| Simple7   | **v1 t=0.25**         | 15,772 | 1,676       | **79.8**     | 75.9         | 0      | 38.8%        | 0.965 / 0.996                    | 15,651 / 121        |
| Simple7   | **v1 t=0.5**          | 15,733 | 1,669       | **79.4**     | 75.6         | 0      | 38.6%        | 0.966 / 0.997                    | 15,536 / 197        |
| Medium20  | paper rnaSPAdes       | 51,736 | 11,360      | 50.4         |              |        |              |                                  |                     |
| Medium20  | paper MetaGT          | 45,620 | 9,999       | 59.4         | 56.5         |        | 37.4%        |                                  | 45,517 / 103        |
| Medium20  | v1 rnaSPAdes (3.15.0) | 51,736 | 11,360      | 50.4         | 50.1         | 3      | –            | –                                |                     |
| Medium20  | **v1 t=0.25**         | 50,349 | 11,293      | **63.1**     | 59.9         | 19     | 35.8%        | 0.851 / 0.988                    | 47,354 / 2,995      |
| Medium20  | **v1 t=0.5**          | 49,875 | 11,180      | **61.1**     | 58.2         | 17     | 35.0%        | 0.852 / 0.988                    | 45,758 / 4,117      |
| Complex32 | paper rnaSPAdes       | 90,883 | 8,656       | 50.1         |              |        |              |                                  |                     |
| Complex32 | paper MetaGT          | 72,148 | 5,950       | 58.7         | 56.4         |        | 37.9%        |                                  | 69,979 / 2,169      |
| Complex32 | v1 rnaSPAdes (3.15.0) | 90,882 | 8,656       | 50.0         | 49.3         | 28     | –            | –                                |                     |
| Complex32 | **v1 t=0.25**         | 84,838 | 8,615       | **63.0**     | 60.6         | 44     | 35.2%        | 0.589 / 0.882                    | 73,418 / 11,420     |
| Complex32 | **v1 t=0.5**          | 83,911 | 8,484       | **61.3**     | 59.0         | 41     | 34.2%        | 0.596 / 0.877                    | 70,528 / 13,383     |

The paper rows are recomputed by `metagt_eval.py` from the paper-era outputs (`/abga/work/andreyp/ci_metagt/paper_assemblies`).
They match Table 2 exactly.

Observations (Simple7):

- rnaSPAdes 3.15.0 reproduces the paper's assembly **exactly** (same counts). The assembly step is deterministic and
  the inputs are the same.
- v1 at either threshold is slightly **above** the paper's MetaGT (79.4–79.8% vs 79.0%). The differences are plausibly
  Prokka 1.14.6 vs the paper-era Prokka, and TransDecoder on "unused" vs "unaligned" transcripts (H3). Threshold 0.25 vs
  0.5 barely matters here (+0.4 pt for 0.25).
- The TransDecoder branch contributes little: 121–197 ORFs out of ~15.7k entries.
- ~39% of the catalogue is antisense at both thresholds, as in the paper-era output (C13).
- kallisto against the catalogue: Spearman 0.965, 98.6% of estimated counts land on catalogue entries matching a
  true transcript.
- Cost (t=0.25 full run incl. assemblies): 5.2 CPU-hours, peak RSS 16.6 GB.

Observations (Medium20):

- rnaSPAdes again reproduces the paper exactly.
- v1 captures **more** than the paper's MetaGT (63.1% at 0.25, 61.1% at 0.5, vs 59.4%), but with ~4.7k more sequences
  and ~1.3k more unaligned to the truth. Lower precision; the extra entries are partly TransDecoder ORFs (3.0–4.1k vs
  121–197 on Simple7) and partly more metaG CDS.
- Genomic misassemblies 17–19 vs 3 for rnaSPAdes (paper reported 7 vs 2 with its own, unknown, procedure).
- kallisto Spearman drops to 0.85 (Simple7 0.965). Only 91% of estimated counts land on entries matching a true transcript.
- Threshold 0.25 gives +2 pt capture over 0.5, with ~470 more entries.
- Cost (t=0.25 incl. assemblies): 8.7 CPU-hours, peak 15.1 GB; COVERED_CDS alone ~1 h single-worker (D1).

Observations (Complex32):

- rnaSPAdes 3.15.0 is near-identical to the paper's (90,882 vs 90,883 transcripts). 99.6% of sequences are identical,
  and 163 of the 370 that differ are reverse complements. Likely multithreading nondeterminism; capture is 50.0 vs 50.1.
- v1 captures **63.0%** vs the paper's 58.7%, again at lower precision: 12.7k more entries, 2.7k more unaligned.
  - Most of the gap is the TransDecoder branch: 11,420 ORFs vs 2,169 in the paper-era output, and 2,590 of v1's
    unaligned entries are TD ORFs (paper era: 372). This fits H3: v1 sends "unused" transcripts to TransDecoder, the
    paper "unaligned" ones.
  - The paper-era output has **0** TD ORFs on Simple7 and 103 on Medium20 (v1: 121 and 2,995).
  - metaG CDS: 73,418 vs 69,979 (Prokka 1.14.6 vs paper-era Prokka, and threshold 0.25 vs 0.5).
- At t=0.5 (the paper's threshold), metaG CDS are 70,528, close to the paper-era 69,979. The TD branch stays ~6×
  larger (13,383 vs 2,169), so the excess there is H3, not the threshold. Capture 61.3% (t=0.25: 63.0%).
- Misassemblies 41–44 vs 28 for rnaSPAdes.
- kallisto Spearman (all) drops to **0.59** (Medium20 0.85, Simple7 0.97). Only 60% of truth transcripts get an
  estimate. On detected transcripts it is 0.88 (Medium20 0.988), so quantification itself also degrades.
  - Hypothesis, not checked: strain-level near-duplicates in Complex32. MMseqs2 dereplication collapses strain copies
    of a gene into one entry, which the evaluator assigns to a single truth transcript. kallisto also splits reads
    between near-identical entries. v2 needs a strain-aware quantification check before reading much into this.
- Cost (t=0.25, assemblies cached): 14 CPU-hours, peak 16.4 GB. **COVERED_CDS 4 h 41 min** single-worker (4 h 53 min
  at t=0.5), Prokka 29 min.
  rnaSPAdes (28 min) and metaSPAdes (15 min) are from an earlier, failed attempt.

D1 scaling of COVERED_CDS (single worker, v1): Simple7 32 s → Medium20 ~1 h → Complex32 4 h 41 min → HumanGut
2 h 19 min. With `covered_cds_perf.patch` and 16 workers: Medium20 6 s, Rumen (283k CDS × 338k contigs) **36 s**.

## Real datasets

No ground truth on real data. The paper protocol is used instead:

- **Completeness:** assembly → CDS predicted on the metaG assembly (Prokka `.ffn` of the same run), captured at ≥ 95%
  single-alignment coverage. Caveat: v1 puts those very CDS into its catalogue, so for MetaGT this mostly counts how
  many metaG CDS were taken over.
- **Quantification:** kallisto (catalogue) vs metaT reads → metaG scaffolds (`minimap2 -ax sr`) + featureCounts on the
  Prokka CDS. Spearman over the catalogue entries that are metaG CDS (common IDs).

| Dataset  | Run                   | # seqs  | metaG CDS / TD ORFs | Complete 95% (metaG CDS) | No-extra 95% | Reverse-only | Spearman vs featureCounts |
| -------- | --------------------- | ------- | ------------------- | ------------------------ | ------------ | ------------ | ------------------------- |
| HumanGut | v1 rnaSPAdes (3.15.0) | 84,427  | –                   | 6.1                      | 0.1          | –            | –                         |
| HumanGut | **v1 t=0.25**         | 77,353  | 13,282 / 64,071     | 32.4                     | 32.3         | 6.3%         | 0.952 (13,282 CDS)        |
| HumanGut | **v1 t=0.5**          | 78,397  | 8,975 / 69,422      | 21.9                     | 21.9         | 4.1%         | 0.954 (8,975 CDS)         |
| Rumen    | v1 rnaSPAdes (3.15.0) | 330,315 | –                   | 12.7                     | 0.8          | –            | –                         |
| Rumen    | **v1 t=0.25** †       | 179,666 | 96,760 / 82,906     | 33.8                     | 33.8         | 20.7%        | 0.984 (96,760 CDS)        |
| Rumen    | **v1 t=0.5** †        | 168,284 | 77,572 / 90,712     | 27.1                     | 27.1         | 17.4%        | 0.986 (77,572 CDS)        |

† with the output-neutral workarounds listed below. Paper (Rumen as "SnailGut"): ρ > 0.98 vs Prodigal + minimap2 +
featureCounts. v1 reproduces that.

Mock16 cannot run in v1 (single-end).

Observations (HumanGut):

- The metaG assembly is small: 79,908 scaffolds with 40,619 Prokka CDS. Only 13,282 of those CDS (33%) are covered
  ≥ 25% by a transcript and enter the catalogue. featureCounts assigns just 30.2% of metaT fragments to a metaG CDS.
  Most of the expressed community is not in the metaG assembly.
- **83% of the catalogue is TransDecoder ORFs** (64,071), so on real data the ORF branch dominates. The H3 rule (which
  transcripts go to TransDecoder) and ORF quality therefore matter far more than on the simulations.
- Reverse-only is 6.3% of all entries. TD ORFs come out in coding orientation, so this is 4,902 / 13,282 = 37% of the
  metaG CDS, consistent with C13 (minus-strand CDS stored antisense).
- rnaSPAdes "no-extra" is 0.1%. Real transcripts almost always run past the CDS (UTRs, operons), unlike the CDS-only
  simulations. This is the realism D12 asks the real datasets for, and the case the v2 extraction (D13) must handle.
- Threshold 0.5 takes 32% fewer metaG CDS (8,975 vs 13,282). The transcripts that no longer count as "used"
  turn into ~5.4k extra TD ORFs, for 1k more entries overall.
- Kallisto vs featureCounts on the shared CDS: Spearman 0.952–0.954.
- Cost (t=0.25): 6.7 CPU-hours, peak 10.6 GB. metaSPAdes 10 min, rnaSPAdes 9 min, Prokka 20 min, **COVERED_CDS
  2 h 19 min** single-worker (1 h 49 min at t=0.5).

**v1 cannot process Rumen as shipped.** metaSPAdes finishes (338,076 scaffolds, ~50 min), then PROKKA aborts on 35
contig IDs longer than 37 characters (C1). Even past that, plain v1's COVERED_CDS would take an estimated 1–2 weeks (D1).
The Rumen baseline therefore runs v1 with two output-neutral workarounds:

- `c1_short_ids.py`: truncate the 35 long IDs (drop trailing coverage digits). The scaffolds go in as `--genome` and the
  rnaSPAdes transcripts from the same failed run as `--transcriptome`; assemblies are unchanged.
- `V1_PERF=1`: `covered_cds_perf.patch` (byte-identical output on Simple7/Medium20) with 16 workers.
- `V1_GFF`: Prokka's own GFF from the stopped PROKKA task. Annotation took 67 min, then its `tbl2asn` step (GenBank
  output metaGT never reads) ran for 2 h 44 min and was stopped (D4). MINIMAP2 stayed cached.
  HumanGut (79,908 scaffolds, 40,619 CDS, no long IDs) runs plain v1.

Observations (Rumen):

- metaG: 338,076 scaffolds, 283,188 Prokka CDS. metaT: 330,315 rnaSPAdes transcripts. Of the CDS, 96,760 (34%) at
  0.25 and 77,572 (27%) at 0.5 enter the catalogue. featureCounts assigns 26.7% of metaT fragments to a metaG CDS.
- TD ORFs are 46% (t=0.25) to 54% (t=0.5) of the catalogue, less dominant than on HumanGut (83–89%) because the
  Rumen metaG assembly is far larger.
- The catalogue (168–180k) is about half the rnaSPAdes size. Unused transcripts without a TransDecoder ORF, or failing
  the hard-coded len ≥ 300 / cov ≥ 1 filter (C4), are dropped.
- Reverse-only: 37,170 / 96,760 = 38% (t=0.25) and 29,230 / 77,572 = 38% (t=0.5) of the metaG CDS. C13 again; the
  rate is the same on every dataset.
- rnaSPAdes no-extra 0.8%: transcripts extend past CDS (UTRs/operons), as on HumanGut.
- Kallisto vs featureCounts Spearman 0.984–0.986 on the shared CDS.
- Cost: metaSPAdes 53 min (peak 17.6 GB), rnaSPAdes 33 min, Prokka annotation 67 min (+ the stalled tbl2asn, D4),
  COVERED_CDS 36 s (patched, 16 workers), kallisto index 2.7 min. Recorded CPU (t=0.25, excl. Prokka): 15.5 h.

## Summary for v2

1. **v1 already beats paper Table 2 on capture** for all three simulations at either threshold (t=0.5: 79.4 / 61.1 /
   61.3% vs 79.0 / 59.4 / 58.7%), but with more entries and more unaligned ones. The acceptance criterion "≥ Table 2
   and ≥ baseline, with higher precision than baseline" pulls two ways: fixing H3 removes ORFs that also add capture.
   Some criteria cannot be checked as worded (Table 2 misassemblies, "completeness ≥ paper"). See open decision O1 in
   revamp-plan.md.
2. **Precision loss comes from the TransDecoder branch (H3).** It has 5–30× more ORFs than the paper-era output on the
   simulations, and makes up 46–89% of the catalogue on real data.
3. **C13 is universal:** ~35–39% of the catalogue on simulations and ~37–38% of the metaG CDS on real data are stored
   antisense.
4. **Real transcripts run past CDS** (rnaSPAdes no-extra 0.1–0.8%), which the CDS-only simulations never exercise. The
   v2 extraction (D13) and the C2/C6 fixes need real-data checks.
5. **Quantification:** fine on Simple7/Medium20 (detected-only ρ 0.99) and on real data vs featureCounts (0.95–0.99),
   weaker on Complex32 (0.88 detected-only). The strain-collapse hypothesis is unchecked.
6. **Performance/robustness:** COVERED_CDS (D1) dominates runtime and is fixed by a ~20-line handle cache. Prokka
   breaks on real metaSPAdes IDs (C1) and stalls in tbl2asn (D4), which supports D3 (Bakta) or pyrodigal.
