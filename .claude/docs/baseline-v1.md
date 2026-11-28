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
| Medium20 | paper rnaSPAdes | 51,736 | 11,360 | 50.4 | | | | | |
| Medium20 | paper MetaGT | 45,620 | 9,999 | 59.4 | 56.5 | | | | |
| Medium20 | v1 rnaSPAdes (3.15.0) | 51,736 | 11,360 | 50.4 | 50.1 | 3 | – | – | |
| Medium20 | **v1 t=0.25** | 50,349 | 11,293 | **63.1** | 59.9 | 19 | 35.8% | 0.851 | 47,354 / 2,995 |
| Medium20 | **v1 t=0.5** | 49,875 | 11,180 | **61.1** | 58.2 | 17 | 35.0% | 0.852 | 45,758 / 4,117 |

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

## Real datasets

_pending (HumanGut, Rumen); Mock16 cannot run in v1 (single-end)._
