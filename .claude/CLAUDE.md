# metaGT — developer notes for Claude

metaGT is a Nextflow DSL2 pipeline that improves a metatranscriptome assembly using a matched
metagenome. It swaps transcripts for the metagenome CDS they cover, adds ORFs from the
remaining transcripts, dereplicates with MMseqs2, and quantifies with kallisto.
Paper: doi:10.3389/fmicb.2022.981458. Upstream: https://github.com/ablab/metaGT (maintainer: Andrey Prjibelski).

**Status (2026-11-28): Phase 0 done on `dev`** (v1 baseline on all paper datasets: [docs/baseline-v1.md](docs/baseline-v1.md)); Phase 1 not started. `main` stays untouched until a full working v2. The code dates from 2021–2023 (nf-core 2021 template) and does
not run on current Nextflow. Decided: re-scaffold on the nf-core template, go straight to a v2.0.0 with
fixed algorithm (correction = proper CDS extraction), Bakta instead of Prokka, samplesheet + per-group
co-assembly + count matrix. The old code is kept only as a baseline and paper reference. Read these before
changing anything:

- [docs/architecture.md](docs/architecture.md): what the current (v1) code does (data flow, params, outputs, scripts)
- [docs/bugs.md](docs/bugs.md): catalogued bugs and flaws with evidence, plus the GitHub issue mapping
- [docs/revamp-plan.md](docs/revamp-plan.md): decisions taken, phased plan, open decisions
- [docs/test-data.md](docs/test-data.md): the paper's benchmark datasets (lab sims on `/abga`, SRA real data), truth files, evaluation protocol, Table 2 targets
- [docs/baseline-v1.md](docs/baseline-v1.md): Phase-0 results of v1 on the paper datasets (vs paper Table 2)
- [docs/testing.md](docs/testing.md): v2 testing system (unit tests + IsoQuant-style per-dataset regression runs with baselines)
- [tools/correction_cases.py](tools/correction_cases.py): synthetic correction cases (fragmented/partial/operon/over-extended/strand…), the seed for v2 regression tests

## Layout (short)

`main.nf` (workflow + nf-core boilerplate) · `modules/local/*.nf` · `modules/nf-core/software/{spades,fastqc}`
(vendored 2021 copies, locally modified) · `subworkflows/local/assembly_*.nf` · `bin/*.py` (helpers on PATH)
· `conf/{base,test,test_full}.config` · `environment.yml` · `nextflow_schema.json` · `lib/` (nf-core Groovy)
· `data/` (toy test data).

## Running / testing

Always run from a scratch directory, never from inside the repo (it has no `.gitignore` yet, so
`work/`, `results/` and `.nextflow*` would end up in the tree):

```bash
cd <scratch> && nextflow run /path/to/metaGT -profile test,conda --outdir results -w work
nextflow lint /path/to/metaGT          # strict-syntax report (Nextflow ≥ 25.04)
NXF_VER=26.10.7 nextflow run /path/to/metaGT -profile test -preview   # parse-only check on a given NF version
```

Nextflow version compatibility of the current code (verified 2026-11-27):

| Nextflow | Result |
|---|---|
| 25.04.4 (local default here) | starts; conda env creation works, then fails at TRANSDECODER (see bugs.md E1) |
| 25.10.x | `Cannot invoke method into() on null object` at main.nf:90 (GitHub issue #7) |
| 26.x (strict syntax default) | config parse error at nextflow.config:157 (`def check_max`) |

Conda env creation takes several minutes: the pipeline builds 2–4 envs.
The test profile only covers genome+transcriptome input. SPAdes, FastQC and kallisto are untested by it.

## Conventions for the revamp

- Don't change scientific behaviour silently. Algorithmic changes (coverage rules, filters, gene
  caller, clustering) must be listed in CHANGELOG and justified in the PR.
- Every new or renamed parameter goes into `nextflow.config` **and** `nextflow_schema.json`.
- Pin tool versions, and give each module a conda spec plus a container.
- The python helpers in `bin/` must work for non-SPAdes FASTA headers and need pytest coverage.
- Keep `docs/` here up to date when architecture or plan decisions change.
