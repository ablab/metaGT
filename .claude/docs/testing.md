# metaGT v2 — testing system (modelled on IsoQuant)

Decided 2026-11-27: unit tests + pipeline regression testing in the style of IsoQuant (`~/IsoQuant3`).

## Reference: how IsoQuant does it (`~/IsoQuant3`)

| Tier | IsoQuant | Runner / trigger |
|---|---|---|
| Unit | `isoquant_tests/test_*.py` (pytest, `tox.ini`: `pytest --cov --cov-branch`, flake8) | `Unit_tests.yml`: GitHub-hosted `ubuntu-latest`, every push/PR |
| Short runs | `isoquant_tests/console_test.py`: CLI runs on bundled toy data | `Short_runs.yml`: self-hosted runner label `[isoquant]`, push/PR to master |
| Pipeline regression | One workflow `.github/workflows/<Dataset>.yml` + one config `isoquant_tests/github/configs/<Dataset>.yaml` per dataset: inputs on `/abga/work/andreyp/ci_isoquant/data`, `run_type` = list of assessments, and a **`baselines:`** block per assessment. Launcher `isoquant_tests/github/run_pipeline.py <cfg> -o $OUTPUT_BASE/<branch>`; `check_value()` passes within ±1% (`tolerance` overridable per config) and writes `new_*_baseline.tsv` | self-hosted `[isoquant]`, weekly cron (skips when there were no commits in 7 days) + `workflow_dispatch` |
| Baseline maintenance | `update_defaults.py`: rewrites the `baselines:` values in a YAML from a finished run's outputs (only metrics already listed) | manual |
| Data integrity | `data_manifest.py generate/verify [--deep]`: committed `configs/data_manifest.tsv` with path, size and SHA-256 of every `/abga` input | `Data_integrity.yml` weekly deep verify; cheap verify on each run |
| Misc | `error_codes.py` (IntEnum exit codes), `performance_counter.py` (max RSS, CPU, wall), `Resume_tests.yml` | |

## metaGT design

### Tier 1: unit tests (GitHub-hosted, every push/PR, minutes)
- **pytest** for every Python helper in `bin/` (or the `metagt-tools` package), with coverage; ruff/flake8.
  - Transcript extraction = correction: one test per synthetic case from `.claude/tools/correction_cases.py`
    (fragmented, partial, operon/intergenic, over-extended, reverse-oriented / minus strand (C13), divergent homolog
    with identity filter, novel tail (C2), unaligned, low-cov). Assert coverage values exactly (no off-by-one, C3),
    coding orientation (translation without internal stops), and per-segment transcript accounting.
  - Header-agnostic parsing (SPAdes, MEGAHIT, Trinity, arbitrary IDs) (C4); GFF edge cases (C11); empty inputs.
  - Count-matrix merging, provenance table, samplesheet → channel helpers.
- **`nextflow lint`** (strict syntax) on the whole pipeline.
- **nf-test** process/subworkflow tests for local modules (nf-core template default), on stub runs where tools are heavy.

### Tier 2: short runs (every push/PR)
- nf-test **pipeline** tests on the tiny dataset (≤ 10 MB cut from base7/Base7_2, hosted per the plan), in variants:
  PE reads → co-assembly → 2-sample count matrix (S2 skewed, so a sample swap fails); a second group; provided
  assemblies + GFF; single-end rows rejected with a clear error (D15); `-resume`. Assert structural outputs (files
  present, matrix shape, all CDS in frame) and loose metric floors. These are not exact baselines.
- Runners: GitHub-hosted (docker/singularity; v2.0 needs no database since D3 switched to pyrodigal) and self-hosted
  `metagt` (conda), mirroring IsoQuant's Short runs.

### Tier 3: pipeline regression (self-hosted, `/abga`, weekly cron + manual dispatch)

**Implemented 2026-12-29 (reduced set):** three tests, Medium20, Complex32 and HumanGut; a fourth,
HumanGut_stranded (the same data with `strandedness=reverse`; the library is ISR), added 2026-12-31:
- Workflow: `.github/workflows/full_tests.yml`.
- Launcher and configs: `tests/github/run_pipeline.py` and `tests/github/configs/<test>.{yaml,csv}`.
- Runner: self-hosted `dx3-metagt` (label `metagt`, in `~/ci/metagt-runner`), 16 CPUs per test, one test at a time.
- Baselines: the release defaults (benchmark arm mm_asm10s40 on e1b6995).
- Check: two-sided, ±1% by default, ±10% for misassemblies. Performance (CPU-hours and peak RSS of the whole run
  from scratch) is checked one-sided: only an increase fails, +50% for CPU-hours and +25% for peak RSS. CPU time
  swings with the host's load: with identical results Medium20 took 5.5–8.1 and Complex32 6.0–8.3 CPU-hours (the
  5.5 run failed the old two-sided check, the 8.3 run the old +25% limit, both on 2026-12-31), almost all of it in
  the two SPAdes tasks. So the CPU-hour baselines are the median of the runs so far; peak RSS is stable (±1%). Every runner run reproduced the benchmark
  values exactly, assemblies included: the pipeline is deterministic on this host.
- Triggers: a weekly schedule (Saturday 01:00 UTC) that tests `dev` and is skipped when dev had no commits outside
  docs in the last 7 days; manual dispatch; and a push to `dev` with `[full-test]` in the head commit message. The
  schedule and dispatch need the workflow file on the default branch (`main`).
- Not done from the plan below:
  - acceptance limits (D21);
  - the data manifest;
  - the other datasets;
  - the variant runs as full-size tests, except stranded. Provided assemblies, two groups, lanes and multi-run
    co-assembly are covered by the nf-tests on the small data instead (2026-12-31): `tests/provided_assemblies.nf.test`
    (truth-checked counts), `tests/two_groups.nf.test`, and `tests/stub.nf.test` (`-stub`, placeholder files, process
    counts). Heavy runs stay on the self-hosted runner; hosted CI only runs these quick tests (each under a minute).

The rest of this section is the original plan.
- `tests/github/run_pipeline.py <cfg.yaml> -o $OUTPUT_BASE/<branch>`: writes a samplesheet from the config, runs
  `nextflow run . -profile <cfg.profile> --input … --outdir …`, then runs the assessments listed in `run_type`,
  compares them with `baselines:` (±1% default, `tolerance` per config), and writes `new_baselines.yaml`.
  Configs also get an `acceptance:` block with one-sided min/max limits (release-blocking). IsoQuant's `check_value`
  is two-sided, so the runner needs both. Its numbers are set with the maintainer after the first complete v2
  benchmark (plan D21). The runner passes evaluator presets explicitly (capture `map-pb`, misassembly `map-pb --min-gap 1000`).
- Assessments (metaGT-specific; protocol in test-data.md):

| run_type | Metrics | Datasets |
|---|---|---|
| `capture` | captured transcripts % (≥ 95%, single alignment, vs TPM ≥ 1 truth), # sequences, # unaligned | sims, replacement mock (O10) |
| `misassembly` | genomic misassemblies (different genomes / ≥ 1 kbp apart); rnaQUAST misassemblies | sims, replacement mock |
| `completeness` | per-CDS fraction captured by a single alignment (real data protocol) | HumanGut, Rumen |
| `catalogue` | # entries, # metaG_CDS, # metaT_ORF, % in coding frame (must be 100%), cluster count | all |
| `quantification` | Spearman all/detected/cluster-level vs truth (sims; RSEM read-name counts) or vs featureCounts with `common_ids` (real), salmon mapping rate, per sample | all with reads |
| `performance` | max peak RSS, total CPU time, wall time, from the Nextflow `trace.txt` (no separate counter needed) | all |

- Configs (one per dataset; inputs live on `/abga/work/andreyp/ci_metagt/data`, or point at the existing
  `/abga/work/andreyp/data/meta/...` paths): `Simple7`, `Medium20`, `Complex32`, `Simple7_mut` (strain divergence),
  `Complex26` (partial overlap), `HumanGut`, `Rumen` (largest: 34M/23M pairs), a multi-sample real set (e.g. HMP2 time
  points), and the replacement mock (O10). Mock16 is dropped (single-end only, D12/D15).
- Port from IsoQuant with minimal changes: `update_defaults.py` (baseline rewrite), `data_manifest.py` + `Data_integrity.yml`
  (size + mtime every run, full SHA-256 monthly), `error_codes.py`, and the "skip if no commits in 7 days" job guard.
- Output: `/abga/work/andreyp/ci_metagt/output/<branch>/<dataset>/`. Nextflow work dirs under
  `/abga/work/andreyp/ci_metagt/work/` with a cleanup policy.
- **Initial baselines**: v1 numbers from Phase 0 (and paper Table 2) are recorded as a *reference* block, not as pass/fail.
  The v2 baselines are set from the first accepted v2 run, then maintained with `update_defaults.py` in the PR that
  changes them (the diff shows the metric change).

### Workflow files (planned)
`Unit_tests.yml` (hosted) · `Short_runs.yml` (self-hosted) · `<Dataset>.yml` × 8 (self-hosted, weekly) ·
`Data_integrity.yml` (weekly deep verify) · `Release_draft.yml`.

## Runner (D18, decided)
Second self-hosted runner on the IsoQuant host, label **`metagt`** (own queue; per-workflow `concurrency`).
Small and medium datasets run weekly (skipped without commits). Complex32 and Rumen run weekly only if pipeline code
(not just docs) changed since their last run.

## nf-core CI (D8)
On top of the above, nf-core inclusion requires: `nf-core pipelines lint`, nf-test pipeline tests on GitHub-hosted
runners with the `test` profile (data in nf-core/test-datasets), and an AWS megatests `test_full` run per release
(Zenodo Simple7/Medium20). After transfer to the nf-core org, Tier 2/3 (self-hosted, `/abga`) keep running from the
`ablab` mirror.
