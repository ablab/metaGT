# metaGT tests and benchmarks

Design: [`.claude/docs/testing.md`](../.claude/docs/testing.md) (IsoQuant-style tiers). Data: [`.claude/docs/test-data.md`](../.claude/docs/test-data.md).

| Path | What |
|---|---|
| `github/metagt_eval.py` | Assessments following the paper protocol: `capture` (minimap2 `-ax map-pb` to expressed transcripts, captured at ≥ 95% single-alignment coverage; reproduces paper Table 2 exactly), `misassembly` (genomic; our definition), `sam2fasta`. |
| `baseline_v1/` | Phase-0 harness that runs **metaGT v1.0.0** (tag) on the paper datasets with minimal overrides (`v1_overrides.config`): Nextflow 25.04.4, TransDecoder 5.5.0, kallisto 0.51.1, SPAdes 3.15.0 + Python 3.9, FastQC failures ignored. `run_v1_baseline.sh <dataset> [thresholds]` runs at CDS coverage 0.25 (plain v1) and 0.5 (paper default; the only patch wires v1's unused `treshhold` variable into the command). Options for datasets plain v1 cannot handle (Rumen): `V1_PERF=1` (`covered_cds_perf.patch`, output-identical COVERED_CDS speed-up), `V1_GENOME`/`V1_TRANSCRIPTOME` (pre-built assemblies, e.g. after `c1_short_ids.py`). `evaluate_v1.py <dataset> <t>` scores a run. |
| `data/make_ci_subset.py` | Builds the tiny CI dataset (400 kb window of *C. acnes* from Simple7, ~30× metaG, two 50k-pair metaT samples, truth GFF/transcripts/counts). |

Lab locations (self-hosted runner): `/abga/work/andreyp/ci_metagt/{data,baseline_v1,envs,conda,paper_assemblies}`.
Evaluation env: `/abga/work/andreyp/ci_metagt/envs/eval` (python 3.11, pysam, minimap2 2.28, samtools, scipy).
