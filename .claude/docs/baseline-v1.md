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
kallisto Spearman = per-truth-transcript estimated vs true read counts (truth from RSEM read names).

## Simulated datasets

| Dataset | Run | # seqs | # unaligned | Captured 95% | No-extra 95% | Misasm | Reverse-only | kallisto Spearman | metaG CDS / TD ORFs |
|---|---|---|---|---|---|---|---|---|---|
| Simple7 | paper rnaSPAdes | 16,132 | 1,670 | 75.8 | | | | | |
| Simple7 | paper MetaGT | 15,511 | 1,628 | 79.0 | 75.2 | | 39.1% | | |
| Simple7 | v1 rnaSPAdes (3.15.0) | 16,132 | 1,670 | 75.8 | 75.1 | 8 | – | – | |
| Simple7 | **v1 t=0.25** | 15,772 | 1,676 | **79.8** | 75.9 | 0 | 38.8% | 0.965 | 15,651 / 121 |
| Simple7 | **v1 t=0.5** | 15,733 | 1,669 | **79.4** | 75.6 | 0 | 38.6% | 0.966 | 15,536 / 197 |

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

## Real datasets

_pending (HumanGut, Rumen); Mock16 cannot run in v1 (single-end)._
