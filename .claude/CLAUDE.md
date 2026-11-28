# metaGT — developer notes for Claude

metaGT is a Nextflow DSL2 pipeline that improves a metatranscriptome assembly using a matched
metagenome. It swaps transcripts for the metagenome CDS they cover, adds ORFs from the
remaining transcripts, dereplicates with MMseqs2, and quantifies with kallisto.
Paper: doi:10.3389/fmicb.2022.981458. Upstream: https://github.com/ablab/metaGT (maintainer: Andrey Prjibelski).

**Status (2026-11-29): Phase 0 and Phase 1a (nf-core skeleton) done on `dev`** (v1 baseline: [docs/baseline-v1.md](docs/baseline-v1.md)); next is 1b (samplesheet + co-assembly). `main` stays untouched until a full working v2. The code dates from 2021–2023 (nf-core 2021 template) and does
not run on current Nextflow. Decided: re-scaffold on the nf-core template, go straight to a v2.0.0 with
fixed algorithm (correction = proper CDS extraction), pyrodigal instead of Prokka (Bakta later), paired-end
reads only, samplesheet + per-group co-assembly + count matrix. The old code is kept only as a baseline and paper reference. Read these before
changing anything:

- [docs/architecture.md](docs/architecture.md): what the current (v1) code does (data flow, params, outputs, scripts)
- [docs/bugs.md](docs/bugs.md): catalogued bugs and flaws with evidence, plus the GitHub issue mapping
- [docs/revamp-plan.md](docs/revamp-plan.md): decisions taken, phased plan, open decisions
- [docs/test-data.md](docs/test-data.md): the paper's benchmark datasets (lab sims on `/abga`, SRA real data), truth files, evaluation protocol, Table 2 targets
- [docs/baseline-v1.md](docs/baseline-v1.md): Phase-0 results of v1 on the paper datasets (vs paper Table 2)
- [docs/testing.md](docs/testing.md): v2 testing system (unit tests + IsoQuant-style per-dataset regression runs with baselines)
- [tools/correction_cases.py](tools/correction_cases.py): synthetic correction cases (fragmented/partial/operon/over-extended/strand…), the seed for v2 regression tests

## Layout (short)

`dev` holds the **v2 skeleton** from the nf-core template (tools 4.2.2, prefix `ablab`, no igenomes/GPU/Codespaces;
merged from the local `TEMPLATE` branch so `nf-core pipelines sync` works). v1 code is only in `legacy-v1` / tag
`v1.0.0`; [docs/architecture.md](docs/architecture.md) describes v1.

`main.nf` · `workflows/metagt.nf` (pipeline logic) · `subworkflows/local/utils_nfcore_metagt_pipeline` (init/completion,
samplesheet parsing) · `modules/nf-core/*` (installed with `nf-core modules install`, tracked in `modules.json`) ·
`conf/{base,modules,test,test_full}.config` · `conf/containers_*.config` (Seqera container/conda-lock pins per
platform) · `nextflow_schema.json` + `assets/schema_input.json` (nf-schema) · `tests/` (nf-test pipeline tests
`*.nf.test`, plus the metaGT benchmark kit: `tests/github/`, `tests/baseline_v1/`, `tests/data/`).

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

## Conventions for the revamp

- Don't change scientific behaviour silently. Algorithmic changes (coverage rules, filters, gene
  caller, clustering) must be listed in CHANGELOG and justified in the PR.
- Every new or renamed parameter goes into `nextflow.config` **and** `nextflow_schema.json`.
- Pin tool versions, and give each module a conda spec plus a container.
- The python helpers in `bin/` must work for non-SPAdes FASTA headers and need pytest coverage.
- Keep `docs/` here up to date when architecture or plan decisions change.
