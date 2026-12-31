# metaGT — developer notes for Claude

metaGT is a Nextflow DSL2 pipeline that improves a metatranscriptome assembly using a matched
metagenome. It swaps transcripts for the metagenome CDS they cover, adds ORFs from the
remaining transcripts, dereplicates with MMseqs2, and quantifies with kallisto.
Paper: doi:10.3389/fmicb.2022.981458. Upstream: https://github.com/ablab/metaGT (maintainer: Andrey Prjibelski).

**Status (2026-11-29): v2 pipeline implemented end to end on `dev`** (Phase 1a–1d; v1 baseline: [docs/baseline-v1.md](docs/baseline-v1.md)); first v2 benchmark runs and 1e (migration note, release) pending. `main` stays untouched until a full working v2. The code dates from 2021–2023 (nf-core 2021 template) and does
not run on current Nextflow. Decided: re-scaffold on the nf-core template, go straight to a v2.0.0 with
fixed algorithm (correction = proper CDS extraction), pyrodigal instead of Prokka (Bakta later), paired-end
reads only, samplesheet + per-group co-assembly + count matrix. The old code is kept only as a baseline and paper reference. Read these before
changing anything:

- [docs/architecture.md](docs/architecture.md): what the current (v1) code does (data flow, params, outputs, scripts)
- [docs/bugs.md](docs/bugs.md): catalogued bugs and flaws with evidence, plus the GitHub issue mapping
- [docs/revamp-plan.md](docs/revamp-plan.md): decisions taken, phased plan, open decisions
- [docs/test-data.md](docs/test-data.md): the paper's benchmark datasets (lab sims on `/abga`, SRA real data), truth files, evaluation protocol, Table 2 targets
- [docs/baseline-v1.md](docs/baseline-v1.md): Phase-0 results of v1 on the paper datasets (vs paper Table 2)
- [docs/benchmark-v2.md](docs/benchmark-v2.md): first end-to-end v2 runs on the same datasets, vs v1 and the paper
- [docs/testing.md](docs/testing.md): v2 testing system (unit tests + IsoQuant-style per-dataset regression runs with baselines)
- [tools/correction_cases.py](tools/correction_cases.py): synthetic correction cases (fragmented/partial/operon/over-extended/strand…), the seed for v2 regression tests

## Layout (short)

`dev` holds the **v2 skeleton** from the nf-core template (tools 4.2.2, prefix `ablab`, no igenomes/GPU/Codespaces;
merged from the local `TEMPLATE` branch so `nf-core pipelines sync` works). v1 code is only in `legacy-v1` / tag
`v1.0.0`; [docs/architecture.md](docs/architecture.md) describes v1.

`main.nf` · `workflows/metagt.nf` (pipeline logic) · `subworkflows/local/assembly` (per-group read concatenation,
metaSPAdes/rnaSPAdes, PREPARE_ASSEMBLY) · `subworkflows/local/utils_nfcore_metagt_pipeline` (init/completion,
`validateSamplesheet()`, `strandednessFromSalmon()`, with nf-test function tests) · `modules/local/*` (prepare_assembly, strandedness_reference, strandedness_detect, extract_transcripts,
catalogue_prepare, mmseqs_easylinclust, catalogue_finalize, merge_counts) · `modules/nf-core/*` (cat/fastq, spades,
pyrodigal, minimap2/align, transdecoder/longorf+predict, salmon/index+quant, fastqc, multiqc; tracked in
`modules.json`) · `bin/metagt_*.py` (helpers: prepare_assembly, strandedness, extract = correction, catalogue, merge_counts) ·
`conf/{base,modules,test,test_full}.config` · `nextflow_schema.json` + `assets/schema_input.json` · `tests/`:
`default.nf.test`, `provided_assemblies.nf.test`, `two_groups.nf.test`, `stub.nf.test` (pipeline tests on `assets/test`), `python/` (pytest for bin/), `github/` (metagt_eval.py, evaluate_v2.py),
`baseline_v1/`, `data/`.

Data flow per group: reads → (CAT_FASTQ) → SPADES_METAG → PREPARE_ASSEMBLY → PYRODIGAL (unless a GFF is provided) →
strandedness detection for `auto` samples (STRANDEDNESS_REFERENCE → SALMON_INDEX_STRANDEDNESS → STRANDEDNESS_DETECT;
decision in `strandednessFromSalmon`) → SPADES_METAT (waits for it) → PREPARE_ASSEMBLY → MINIMAP2_ALIGN (transcripts → contigs) → EXTRACT_TRANSCRIPTS (selected CDS + metaG-absent segments) →
TRANSDECODER (segments) → CATALOGUE_PREPARE → MMSEQS_EASYLINCLUST → CATALOGUE_FINALIZE → SALMON_INDEX → SALMON_QUANT
(every metaT sample) → MERGE_COUNTS → MultiQC.

## Running / testing

Run from a scratch directory (the template `.gitignore` covers `work/`, `results/`, `.nextflow*`, but keep the tree
clean anyway). Tools: `/abga/work/andreyp/ci_metagt/envs/nfcore` (nf-core 4.2.2, nf-test 0.9.5, pre-commit, node).

```bash
cd <scratch> && NXF_VER=26.10.7 nextflow run /path/to/metaGT -profile test,conda --outdir results -w work
NXF_VER=26.10.7 nextflow lint /path/to/metaGT                      # strict syntax (also 25.10.9)
PATH=/abga/work/andreyp/ci_metagt/envs/nfcore/bin:$PATH nf-core pipelines lint --dir /path/to/metaGT
PATH=/abga/work/andreyp/ci_metagt/envs/nfcore/bin:$PATH PRE_COMMIT_HOME=/abga/work/andreyp/ci_metagt/pre-commit-cache \
  pre-commit run --all-files                                       # prettier etc., as in the linting CI job
```

Supported Nextflow: `!>=25.10.4` (manifest). Verified 2026-11-29: the skeleton's test profile (FastQC + MultiQC on
nf-core test data) passes with conda on **25.10.9 and 26.10.7**. `nextflow lint` is clean on both; 26.10 only warns
about `when:` in the upstream FastQC/MultiQC modules. This host has no docker/singularity, so containers are tested
in hosted CI only. Don't run two pipelines at once that build the same conda env for the first time: they clobber
each other's downloads in `~/miniconda3/pkgs`.

Prettier (pre-commit) also formats the markdown under `.claude/`; run pre-commit before committing.

Unit tests: `/abga/work/andreyp/ci_metagt/envs/eval/bin/python -m pytest tests/python` (bin/ helpers) and
`NFT_WORKDIR=/abga/work/andreyp/ci_metagt/nft-work NXF_CONDA_CACHEDIR=/abga/work/andreyp/ci_metagt/conda_v2 nf-test test --profile +conda`
(samplesheet function tests + pipeline snapshot). Benchmark runs: from a `git archive` snapshot under
`/abga/work/andreyp/ci_metagt/v2_runs/code/<commit>` (bin/ scripts are staged at task start, so never point a long
run at the working tree), scored with `tests/github/evaluate_v2.py`.

Full-size regression tests (Medium20, Complex32, HumanGut, HumanGut_stranded): `.github/workflows/full_tests.yml` runs
`tests/github/run_pipeline.py tests/github/configs/<test>.yaml -o /abga/work/andreyp/ci_metagt/output/<branch>` on the
self-hosted runner `metagt` (`~/ci/metagt-runner`). It runs weekly on dev, skipped without non-doc commits; the
schedule needs the file on `main`. Push to dev with `[full-test]` in the commit message to run it now. When results
change on purpose, update the baselines in the same commit (`--skip-eval --update-baselines` on the finished run).

## Conventions for the revamp

- Don't change scientific behaviour silently. Algorithmic changes (coverage rules, filters, gene
  caller, clustering) must be listed in CHANGELOG and justified in the PR.
- Every new or renamed parameter goes into `nextflow.config` **and** `nextflow_schema.json`.
- Pin tool versions, and give each module a conda spec plus a container.
- The python helpers in `bin/` must work for non-SPAdes FASTA headers and need pytest coverage.
- Keep `docs/` here up to date when architecture or plan decisions change.
