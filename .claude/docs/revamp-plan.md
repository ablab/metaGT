# metaGT — revamp plan

Bug IDs (A1, B2, C13, H2, …) refer to [bugs.md](bugs.md); datasets to [test-data.md](test-data.md).

## Decisions taken (2026-11-27)

| ID  | Decision                                                                                                                                                                                                                                                                                      |
| --- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| D1  | **Re-scaffold on the current nf-core template** and port the logic. Do not migrate the 2021 tree.                                                                                                                                                                                             |
| R   | **No "rescue" release.** Go straight to the fixed algorithm. The old code serves only as a **baseline**. Next release is **v2.0.0** (breaking: CLI, inputs, outputs).                                                                                                                         |
| D3  | **Bakta replaces Prokka** for metaG annotation.                                                                                                                                                                                                                                               |
| D4  | **Samplesheet input + merged count matrix** across metaT samples.                                                                                                                                                                                                                             |
| D9  | **Co-assembly** when a group has multiple samples (metaG reads together, metaT reads together).                                                                                                                                                                                               |
| D5  | Benchmarks = the paper's datasets. Simulated sets come from the **lab copy on `/abga`** (identical to Zenodo 10.5281/zenodo.7152149; no download needed). Real Mock16, HumanGut and Rumen come from SRA.                                                                                      |
| D12 | Real-data validation (operon/UTR realism the CDS-only sims lack) = Mock16, HumanGut, Rumen.                                                                                                                                                                                                   |
| D13 | **"Transcript correction" = proper CDS extraction** for transcripts covering a gene partially, in several fragments, or with excess sequence. Implement it in the transcript-extraction step, fixing the defects found in the synthetic check (bugs.md §H). No RNA-consensus step is planned. |
| D14 | The SRA IDs are right: the paper's "SnailGut" is **bovine rumen** (PRJNA448333). Called **Rumen** in our benchmarks.                                                                                                                                                                          |
| D11 | **Quantification = salmon selective alignment** (`--softclip`, so fragments overhanging CDS ends still count). kallisto appears only as the v1 baseline.                                                                                                                                      |
| D15 | **metaG assembler**: metaSPAdes on the group's concatenated PE reads; **automatic MEGAHIT** for SE/mixed groups (Mock16); `--metag_assembler megahit` to force it.                                                                                                                            |
| D16 | **Bakta DB**: download `light` by default; `--bakta_db <path>` overrides. Persistence via a **cache-dir param** (D20, design in 1c).                                                                                                                                                          |
| T   | **Testing = unit tests + IsoQuant-style pipeline regression** (per-dataset YAML configs with baselines, weekly self-hosted runs on `/abga`). Design: [testing.md](testing.md).                                                                                                                |
| D10 | **Thin wrapper flags** (kept; dropped only if nf-core review insists) `--genome/--transcriptome/--dna_reads/--rna_reads` build a one-group samplesheet (each read pair = one sample); mutually exclusive with `--input`; the generated samplesheet is saved to `pipeline_info/`.              |
| D2  | **Seqera Containers** (community.wave.seqera.io) for metaGT's own helper modules, built from each module's `environment.yml`; nf-core modules keep their own containers.                                                                                                                      |
| D8  | **Aim for nf-core inclusion** (future nf-core/metagt). Prokaryote-focused; positioned as the metagenome-guided complement to nf-core/metatdenovo. Implications below.                                                                                                                         |
| D18 | Tier 2/3 CI on the IsoQuant host as a **second self-hosted runner, label `metagt`**.                                                                                                                                                                                                          |
| D19 | nf-core proposal **after a working v2 alpha** with benchmark numbers.                                                                                                                                                                                                                         |
| D20 | Bakta DB persistence via **`--db_cache` + storeDir** (users set it once in their own Nextflow config); no writes to `$HOME`.                                                                                                                                                                  |
| D21 | **Acceptance numbers from the v1 baseline** (2026-11-29). v1 already beats Table 2 capture, so: capture ≥ v1 t=0.5 (−1 pt slack), #unaligned ≤ paper-era MetaGT, misassemblies ≤ v1 t=0.5 (our definition), Rumen ρ ≥ 0.98, HumanGut ρ ≥ v1 (0.95). See the Acceptance paragraph.             |

## Guiding principles

1. **Measure before and after.** Baseline metrics from the old code exist before the new algorithm is
   judged, and every algorithmic choice is backed by a benchmark number.
2. **Freeze the paper version.** Tag `70395bb` as `v1.0.0` / `paper-2022` and keep a `legacy-v1` branch.
   Note that the paper's numbers most likely came from the Dec-2021 state (threshold 0.5) (bugs.md §H).
3. **One source of truth.** Params in config + schema (nf-schema), versions in `manifest.version` + CHANGELOG,
   tools pinned per module (conda + container), software versions via topic channels.
4. **Fail loudly.** No silent subsetting or random pairing (B1, B2): the samplesheet defines every relationship.

---

## Phase 0: freeze, baseline, test data (old repo; no behaviour change)

- [x] Tag `70395bb` → `v1.0.0`; `legacy-v1` branch created. _(README note that v1 needs Nextflow ≤ 25.04 and
      TransDecoder ≤ 5.5.0 (E1): pending; goes with the v2 README since `main` stays untouched.)_
- [x] **Real data download** (lab benchmark dir): SRA Mock16 (SRR10175826/SRR10175815; effectively single-end 75 bp),
      HumanGut (SRR5947833/SRR5947907), Rumen (SRR8397925/SRR8416101) via `fasterq-dump`. Locate the
      **Mock16 reference genomes** (Ternus et al. 2021 / PRJNA573690).
- [x] **Baseline runs** of the old code (Nextflow 25.04 + overrides: TransDecoder 5.5.0, a kallisto that runs on AVX2)
      on Simple7/Medium20/Complex32 (`/abga` base7/base20/complex35), HumanGut and Rumen. Mock16 cannot run (single-end).
      Run both current `main` (0.25) and `--threshold 0.5` by patching a scratch copy. Record the paper metrics
      (captured ≥ 95% single alignment, unaligned, misassemblies), catalogue precision, kallisto correlation,
      runtime and memory. **Compare against paper Table 2.** _Done 2026-11-28: [baseline-v1.md](baseline-v1.md). Rumen
      needed output-neutral workarounds (C1 IDs, D1 perf patch, D4 ready GFF)._
- [~] **Benchmark kit** = Tier 3 of [testing.md](testing.md) (`tests/github/`, IsoQuant-style). It follows the paper protocol
  (test-data.md §Evaluation): truth builders (expressed genes from RSEM TPM; counts from read names), the
  captured-transcripts metric at 95%, the genomic misassembly check, rnaQUAST, CDS completeness for real data,
  quantification correlation (truth for sims; Spearman vs Prodigal+featureCounts for real data). Also a
  **strand-aware check**: catalogue CDS must translate without internal stops (catches C13-type bugs).
  _Done: `tests/github/metagt_eval.py` (capture, misassembly, frame, quant incl. detected-only, realquant,
  truth-counts). Pending: rnaQUAST, the YAML/run_pipeline.py runner (built with v2)._
- [~] **CI dataset**: cut from `/abga` base7/Base7_2 (identical to Zenodo Simple7; cite Zenodo for provenance):
  1–2 small replicons, reads selected by read name, ~20–30× metaG, two disjoint metaT read subsets = 2 samples,
  plus a tiny **single-end** variant. A few MB, committed under `assets/test/` (or a GitHub release asset).
  Include truth GFF and counts so CI can assert sanity thresholds. _Built: `tests/data/make_ci_subset.py` →
  `/abga/.../ci_subset/simple7_cacnes_400k` (23 MB). Pending: single-end variant, hosting (with v2 scaffolding)._

## Phase 1: metaGT v2.0.0 on the nf-core template

### 1a. Skeleton

- [x] `nf-core pipelines create` (custom prefix `ablab`, no igenomes/GPU/Codespaces), nf-core/tools 4.2.2. Merged into
      `dev` from a local `TEMPLATE` branch (`--allow-unrelated-histories`) so `nf-core pipelines sync` works; v1 code
      removed from `dev` (kept in `legacy-v1`, tag `v1.0.0`). _2026-11-29._
- [x] From the template: nf-schema (validation, `--help`, summary, samplesheet), `resourceLimits`,
      `conf/modules.config`, process labels, topic-channel `versions`, MultiQC, nf-test, Seqera container/conda-lock
      configs, hosted CI (nf-test + linting workflows). Lint: `nf-core pipelines lint` 0 failures. `nextflow lint` is
      clean on 25.10.9 and 26.10.7. The test profile passes with conda on both.
- [ ] Self-hosted CI per [testing.md](testing.md): Tier 2 short runs and Tier 3 weekly regression on `/abga` (label
      `metagt`). Built once there is pipeline logic to test (1c/1d).
- [ ] docker/singularity: not available on the lab host, so hosted CI only.
      Covers A1–A8, E2, E5, F3, F6 once 1b–1d replace the template workflow.

### 1b. Inputs and multi-sample model (D4, D9)

- [ ] Samplesheet (draft): `sample, group, type{metagenome,metatranscriptome}, fastq_1, fastq_2, assembly`.
      A row with only `assembly` = a provided metaG assembly/MAG set or metaT assembly. `fastq_2` empty = single-end.
- [ ] Per `group`, **co-assembly**: all metaG reads → one metaSPAdes run, all metaT reads → one rnaSPAdes run
      (SPAdes takes multiple libraries). Provided assemblies/MAGs are concatenated with sample-prefixed contig IDs
      (issue #5). One catalogue per group. **Every** metaT sample is quantified → `counts.tsv` + `tpm.tsv` (issue #6, B2, B3).
      **metaSPAdes accepts only a single, paired-end short-read library** (verified in the SPAdes 4.3.0 docs,
      `docs/running.md`). So multi-sample metaG co-assembly = **concatenate** the group's PE reads into one library;
      watch memory and time on large groups. rnaSPAdes takes multiple libraries natively.
- [ ] **Single-end support is required** (Mock16), which metaSPAdes cannot do. SE (or mixed SE/PE) metaG groups go to
      **MEGAHIT** (D15). rnaSPAdes `-s` for SE metaT; salmon SE mode (`-r`, libtype auto) (B6).
- [ ] Drop `--yaml` (E4). Shortcut flags `--genome/--transcriptome/--dna_reads/--rna_reads` → one-group samplesheet, saved to `pipeline_info/` (D10).

### 1c. Modules

- [ ] nf-core modules: `fastqc`, `fastp`, `spades` (4.x; `-m` from `task.memory`), `minimap2/align`, `samtools/*`,
      **`bakta/bakta` + `bakta/baktadbdownload`**, `mmseqs/*` (or local easy-linclust), `transdecoder/*` or
      `pyrodigal` for transcripts, **`megahit`**, **`salmon/index` + `salmon/quant`** (D11), `multiqc`.
- [ ] **Bakta specifics** (v1.12.x): run with `--meta` (metagenome CDS prediction) and **`--keep-contig-headers`**,
      so the GFF seqids stay identical to the contig IDs in the BAM. Verify Bakta's default renaming on a real run.
      DB v6.0 sizes: `light` 1.3 GB zipped / 3.9 GB unpacked; `full` 30 / 84 GB.
- [ ] **Bakta DB resolution (D16 + D20, nf-core-compatible)**: 1. `--bakta_db <path>` given → validate (`version.json`, DB schema major version matches the pinned Bakta) → use. 2. else **download** (`--bakta_db_type light` default, `full` optional) with nf-core `BAKTA_BAKTADBDOWNLOAD`: - if `--db_cache <dir>` is set: `storeDir "${db_cache}/bakta/<type>-v<db_version>"`, so later runs with the same
      `db_cache` reuse it without downloading. This is the "remember" mechanism. - otherwise into the work dir, published to `${outdir}/databases/` only with `--save_db`.
      The pipeline never writes outside work/outdir/db_cache. Docs show persisting once via the user's own
      `~/.nextflow/config` (`params.db_cache = '/shared/dbs'` or `params.bakta_db = …`) or `-params-file`. On offline
      compute nodes: pre-fetch with `-entry DOWNLOAD_DB` or pass `--bakta_db`. The resolved DB is printed in the run summary. Skip features we don't
      use (`--skip-crispr --skip-plot --skip-ori --skip-gap …`) to save time. Large co-assemblies (Rumen 34M pairs)
      may need contig chunking + parallel Bakta + GFF merge. Benchmark runtime. Keep a per-row GFF override.
      Bonus: Bakta product names can annotate the final catalogue.
- [ ] Local modules: `EXTRACT_TRANSCRIPTS` (= correction, below), `BUILD_CATALOGUE` (clustering + provenance table),
      `MERGE_COUNTS`.
- [ ] Python helpers: one small, typed, pytest-covered module set (`bin/metagt_*.py` or a tiny `metagt-tools`
      package with its own container). It must work with any FASTA header style (C4). Seed the tests from
      `.claude/tools/correction_cases.py`.

### 1d. Transcript extraction = correction (D13; benchmarked vs baseline)

Spec, each point backed by a synthetic case in the regression suite:

- [ ] **CDS coverage** (C3, D1): one pass over the BAM per contig; coverage from CIGAR M/=/X blocks (`get_blocks()`);
      correct 1-based inclusive boundaries (fully covered = 1.0); alignment filters: primary/supplementary only,
      `aln_min_identity` (from NM), `aln_min_mapq`, `aln_min_len`. The T6 case (88% homolog) must be configurable
      to reject. Genome loaded once; GFF parsed directly (no SQLite). Target: minutes on Complex32.
- [ ] **Selection**: CDS with union coverage ≥ `cds_min_coverage` (**default 0.5 as in the paper**; tune by
      benchmark) (H1, C7). Fragmented, partial and over-extended cases are handled by taking the genomic CDS (✓ today).
- [ ] **Orientation**: output every CDS in coding orientation (`use_strand=True` for all) (**C13**). Assert by
      translation (no internal stops) in tests.
- [ ] **Per-segment transcript accounting** (C2): track which _query intervals_ of each transcript are explained
      by selected CDS. Unexplained intervals ≥ `min_unexplained_len` go to ORF calling: uncovered genes in operon
      transcripts (T4 case), novel/soft-clipped tails (T9 case), plus fully unaligned transcripts (H3: as in the paper).
- [ ] **Transcript filters** (C4): length from the sequence; coverage filter optional (SPAdes header if present);
      params `min_transcript_len`, `min_transcript_cov`.
- [ ] **ORF calling on unexplained sequence** (C5): `TransDecoder.Predict` or pyrodigal (meta). Pick by benchmark
      precision. Handle empty input.
- [ ] **Labels and provenance** (H4, C8): every catalogue entry tagged `metaG_CDS` (with covered fraction and
      supporting transcripts) or `metaT_ORF`. Keep the MMseqs2 membership → `catalogue.tsv`. Option to exclude the
      metaT-ORF branch (paper feature).
- [ ] **Quantification** (C6, D11): salmon selective alignment with `--softclip` against the catalogue; per-sample
      `quant.sf` → merged `counts.tsv` / `tpm.tsv`. Judged on truth correlation (sims) and Spearman vs featureCounts
      (HumanGut, Rumen), compared with the v1 kallisto baseline. CDS ± flanks only if overhang loss persists.
- [ ] minimap2 preset (C9): reuse the `metaT/gene_cov/minimap` experiment.

### 1e. Docs and release

- [ ] README (`nextflow run ablab/metaGT -r 2.0.0 -profile docker --input samplesheet.csv`), `docs/usage.md`,
      `docs/output.md`, a v1 → v2 migration note (F1, F2, F5). Document Bakta DB setup.
- [ ] CHANGELOG with the benchmark table vs v1 and paper; tag v2.0.0; GitHub release; Zenodo DOI for the software.
- [ ] Reply to and close issues #3, #5, #6, #7.

**Acceptance for v2.0.0** (numbers fixed by D21 from [baseline-v1.md](baseline-v1.md)): CI green (NF 25.10 + 26.10;
conda/docker/singularity). On Simple7 / Medium20 / Complex32:

- captured transcripts (95% single alignment) ≥ v1 at t=0.5 (79.4 / 61.1 / 61.3%), with up to 1 pt slack;
- **#unaligned ≤ paper-era MetaGT** (1,628 / 9,999 / 5,950);
- genomic misassemblies (our definition, map-pb) ≤ v1 at t=0.5 (0 / 17 / 41);
- all catalogue CDS in coding orientation (reverse-only ≈ 0);
- the count matrix correlates with truth for all samples.

Mock16 (single-end), HumanGut and Rumen run end-to-end with default resources. Spearman vs minimap2 + featureCounts
must be Rumen ≥ 0.98 and HumanGut ≥ 0.95 (v1). Completeness is reported, not gated. Runtime ≤ baseline.

## nf-core inclusion (D8): implications and checklist

Developed under `ablab/metaGT` to nf-core standards; transferred to the nf-core org after acceptance.

- [ ] **Propose after a working v2 alpha (D19)**, with v2 benchmark numbers (proposals repo issue + `#new-pipelines` Slack).
      Lead with the niche: metagenome-guided correction, Table 2 gains. Risk: nf-core may ask for changes or a merge
      into nf-core/metatdenovo. Mitigation: follow nf-core standards from day one, and keep the correction/catalogue logic
      in self-contained modules/subworkflow so it could be ported into metatdenovo if required.
- [ ] Template **with** nf-core features (`nf-core pipelines create`, name `metagt`), `nf-core pipelines lint` clean,
      `dev` branch for development and `main`/`master` for releases, TEMPLATE-branch syncs.
- [ ] License MIT ✓ (already). Contributors/credits in `CITATIONS.md`, `README`.
- [ ] Use **nf-core/modules** wherever they exist (spades, megahit, bakta, salmon, mmseqs, minimap2, samtools, fastp,
      fastqc, multiqc). Contribute generic new ones upstream. Keep metaGT-specific logic as local modules with
      Seqera containers (D2).
- [ ] Test data: the `test` profile's few-MB dataset goes to **nf-core/test-datasets** (branch `metagt`), not the repo.
      A **`test_full`** profile for the AWS megatests uses the Zenodo Simple7 (or Medium20) data, which is public.
- [ ] Docs in nf-core format: `docs/usage.md`, `docs/output.md`, schema-driven parameter docs, MultiQC report.
- [ ] Review risks to settle before proposing:
  - Bakta DB persistence: resolved by D20 (cache-dir param, no `$HOME` writes).
  - **Shortcut flags (D10)**: kept; if nf-core review objects, remove them and point to the samplesheet (plus a small
    generator script).
  - **Self-hosted regression CI** (testing.md Tier 2/3) can't run in the nf-core org on the `/abga` runner. It stays
    in the `ablab` fork/mirror. nf-core CI = lint + nf-test on hosted runners + AWS `test_full`.

## Phase 2: v2.x follow-ups

- [ ] Hybrid / long-read assembly (issue #1), using the ONT/PacBio sets of the lab sims.
- [ ] Catalogue functional annotation beyond Bakta products (eggNOG-mapper / InterProScan; cf. `metaT/interpro/`).
- [ ] Explore RNA-side consensus for divergent strains using Base7_mut/Base20_mut (not planned for v2.0).
- [ ] Eukaryote support explicitly out of scope unless requested (C12).

---

## Open decisions

D1–D20 decided 2026-11-27/28 (D6 was superseded by the samplesheet design and D7 folded into the 1d extraction spec).

None. O1 (acceptance numbers) was decided 2026-11-29 as D21.
