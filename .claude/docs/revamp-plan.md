# metaGT — revamp plan

Bug IDs (A1, B2, C13, P1, …) refer to [bugs.md](bugs.md). Performance bugs are **P1–P4**; **D-numbers are decisions**.
Datasets are described in [test-data.md](test-data.md).
Revised 2026-11-29 after an independent review; see [Review log](#review-log-2026-11-29).

## Decisions

| ID  | Decision                                                                                                                                                                                                                                                                                                                                   |
| --- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| D1  | **Re-scaffold on the current nf-core template** and port the logic. Do not migrate the 2021 tree.                                                                                                                                                                                                                                          |
| R   | **No "rescue" release.** Go straight to the fixed algorithm. The old code serves only as a **baseline**. Next release is **v2.0.0** (breaking: CLI, inputs, outputs).                                                                                                                                                                      |
| D3  | _Revised 2026-11-29._ **Gene prediction = pyrodigal (`-p meta`)** on the metaG assembly (nf-core `pyrodigal` module, no database). Bakta, including all its prediction types (rRNA/tRNA/ncRNA/sORF, not only CDS), is later development (Phase 2). Was: Bakta replaces Prokka.                                                             |
| D4  | **Samplesheet input + merged count matrix** across metaT samples.                                                                                                                                                                                                                                                                          |
| D9  | **Co-assembly** per group: the group's metaG reads → one metaSPAdes run, its metaT reads → one rnaSPAdes run.                                                                                                                                                                                                                              |
| D15 | _Revised 2026-11-29._ **Paired-end reads only** in v2.0, following metaSPAdes' restriction (one PE library). No MEGAHIT, no single-end input. Was: automatic MEGAHIT for SE/mixed groups.                                                                                                                                                  |
| D5  | Benchmarks = the paper's datasets. Simulated sets come from the **lab copy on `/abga`** (identical to Zenodo 10.5281/zenodo.7152149). Real HumanGut and Rumen come from SRA.                                                                                                                                                               |
| D12 | _Revised 2026-11-29._ Real-data validation (operon/UTR realism the CDS-only sims lack) = **HumanGut, Rumen**. Mock16 is dropped (single-end only, so unusable under D15); the maintainer will pick a replacement mock (O10).                                                                                                               |
| D13 | **"Transcript correction" = proper CDS extraction** for transcripts covering a gene partially, in several fragments, or with excess sequence. Implemented in the transcript-extraction step (1d). No RNA-consensus step.                                                                                                                   |
| D14 | The SRA IDs are right: the paper's "SnailGut" is **bovine rumen** (PRJNA448333). Called **Rumen** in our benchmarks.                                                                                                                                                                                                                       |
| D11 | **Quantification = salmon selective alignment** against the catalogue. Overhang handling (`--softclipOverhangs` vs `--softclip`) is decided by benchmark (O7). kallisto appears only as the v1 baseline.                                                                                                                                   |
| D16 | _Deferred 2026-11-29 with Bakta (D3)._ Bakta DB: download `light` by default, `--bakta_db <path>` overrides. v2.0 needs no database.                                                                                                                                                                                                       |
| D20 | _Deferred 2026-11-29 with Bakta (D3)._ DB persistence via `--db_cache` + storeDir; no writes to `$HOME`.                                                                                                                                                                                                                                   |
| T   | **Testing = unit tests + IsoQuant-style pipeline regression** (per-dataset YAML configs, weekly self-hosted runs on `/abga`). Design: [testing.md](testing.md).                                                                                                                                                                            |
| D10 | **Thin wrapper flags** (kept; dropped only if nf-core review insists): `--genome/--transcriptome/--dna_reads/--rna_reads` build a one-group samplesheet; mutually exclusive with `--input`; the generated samplesheet is saved to `pipeline_info/`.                                                                                        |
| D2  | **Seqera Containers** (community.wave.seqera.io) for metaGT's own helper modules, built from each module's `environment.yml`; nf-core modules keep their own containers.                                                                                                                                                                   |
| D8  | **Aim for nf-core inclusion** (future nf-core/metagt). Prokaryote-focused; positioned as the metagenome-guided complement to nf-core/metatdenovo.                                                                                                                                                                                          |
| D18 | Tier 2/3 CI on the IsoQuant host as a **second self-hosted runner, label `metagt`**.                                                                                                                                                                                                                                                       |
| D19 | nf-core proposal **after a working v2 alpha** with benchmark numbers.                                                                                                                                                                                                                                                                      |
| D21 | _Revised 2026-11-29._ **No fixed acceptance gates for v2.0 yet.** Build the full pipeline, benchmark it end-to-end with the same evaluator as [baseline-v1.md](baseline-v1.md), and check it is not much worse than v1 / the paper. The maintainer and Claude then set the v2 regression thresholds together, on the latest tool versions. |
| D22 | _2026-11-29._ The **v1 user advisory** (C13 antisense CDS and the v1 run recipe) goes out **with the v2 release** in the migration note, not before.                                                                                                                                                                                       |

D6 was superseded by the samplesheet design, D7 folded into 1d, D17 unused.

## Guiding principles

1. **Measure before and after.** Every algorithmic choice is backed by a benchmark number. Regression thresholds come
   after the first complete v2 benchmark (D21).
2. **Know which code the paper describes.** The paper text matches the code of **2022-09-26** (`b786a2d`/`c6ac01a`):
   threshold 0.5 and TransDecoder on unaligned transcripts only. That state is tagged `paper-2022`.
   v1.0.0 (`70395bb`, branch `legacy-v1`) is the last v1 release. It differs in threshold (0.25) and ORF rule
   ("unused" transcripts), as described in bugs.md §H.
3. **One source of truth.** Params in config + schema (nf-schema), versions in `manifest.version` + CHANGELOG,
   tools pinned per module (conda + container), software versions via topic channels.
4. **Fail loudly.** No silent subsetting or random pairing (B1, B2): the samplesheet defines every relationship.

---

## Phase 0: freeze, baseline, test data — done (2026-11-28)

- [x] Tag `v1.0.0` (`70395bb`) and branch `legacy-v1`; tag `paper-2022` (`c6ac01a`). Pushed to GitHub on 2026-12-30, with the `TEMPLATE` branch.
- [x] Real data from SRA/ENA: HumanGut and Rumen (Mock16 downloaded too, now dropped, D12).
- [x] **v1 baselines** on Simple7/Medium20/Complex32, HumanGut and Rumen at t=0.25 and t=0.5, compared with paper
      Table 2: [baseline-v1.md](baseline-v1.md). Rumen needed output-neutral workarounds (C1 IDs, P1 perf patch, P4
      ready GFF).
- [x] Evaluation kit `tests/github/metagt_eval.py`: capture, misassembly, frame, quant (all + detected), realquant,
      truth-counts. Pending, built with v2: rnaQUAST, the YAML/`run_pipeline.py` runner.
- [x] CI subset `tests/data/make_ci_subset.py` → `assets/test/` in the repo (2026-12-29: 5.7 MB, 200 kb window, metaG holes so
      every extraction path fires, S2 skewed per gene; `-profile test` via the shortcut flags). Variant nf-tests on the
      same data (2026-12-31): provided assemblies + GFF, two groups via `--input`, and a `-stub` wiring test (lanes,
      multi-run co-assembly, stranded groups). Still pending: a second group from another replicon window.
      `test_full`: Medium20 from Zenodo (`assets/samplesheet_full.csv`).

## Phase 1: metaGT v2.0.0 on the nf-core template

1d's core library (coverage, selection, segment accounting) needs only BAM + GFF + FASTA. It can be developed and
unit-tested in parallel with 1b/1c, and tried without Nextflow on the Phase-0 files under `baseline_v1/runs/`.

### 1a. Skeleton — done (2026-11-29)

- [x] `nf-core pipelines create` (custom prefix `ablab`, no igenomes/GPU/Codespaces), nf-core/tools 4.2.2. Merged into
      `dev` from a local `TEMPLATE` branch (`--allow-unrelated-histories`) so `nf-core pipelines sync` works; v1 code
      removed from `dev`.
- [x] From the template: nf-schema, `resourceLimits`, `conf/modules.config`, process labels, topic-channel `versions`,
      MultiQC, nf-test, Seqera container/conda-lock configs, hosted CI. `nf-core pipelines lint` has 0 failures,
      `nextflow lint` is clean on 25.10.9 and 26.10.7, and the test profile passes with conda on both.
- [ ] Self-hosted CI (testing.md Tier 2/3, label `metagt`) once there is pipeline logic to test. docker/singularity
      are tested in hosted CI only (none on the lab host). Hosted CI must run a **pinned** 26.10.x as well as
      25.10.4: the template's `latest-everything` job is continue-on-error.

### 1b. Inputs and multi-sample model (D4, D9, D15) — done (2026-11-29)

- [x] **Samplesheet:** `sample, group, type{metagenome,metatranscriptome}, fastq_1, fastq_2, assembly, gff, strandedness`.
  - Reads rows must be paired (`fastq_1` + `fastq_2`). Single-end rows are rejected by schema validation (D15).
  - Each group needs ≥ 1 metaG source (reads or assembly) and ≥ 1 metaT **reads** row (quantification needs reads).
  - If a group has both an assembly and reads of the same type, the assembly wins. metaG reads are then ignored
    with a warning; metaT reads are still used for quantification (B7).
  - `gff` is allowed only with `assembly`, and its seqids must be a subset of the FASTA IDs (C11). It replaces gene
    prediction for that assembly.
  - Contig IDs are prefixed with the sample only on collision; FASTA and GFF are rewritten together. The contig →
    sample/MAG mapping goes into `catalogue.tsv` (issue #5).
  - An empty assembly is an error naming the sample (B8).
  - Uncompressed FASTQ is accepted. The schema pattern is widened, because the `/abga` sims are partly uncompressed.
- [x] **Strandedness** (`auto`/`unstranded`/`forward`/`reverse`, default `auto`, as in nf-core/rnaseq).
  - A group whose metaT samples disagree is assembled unstranded.
  - Stranded groups get rnaSPAdes `--ss rf|fr`, so transcripts come out in sense orientation; sense-only CDS
    coverage (on by default); ORF calling on the transcript strand only (C5).
  - **`auto` is detected (decided 2026-12-31, for v2.0.0):** first 1M pairs of each `auto` sample against the group's
    metagenome CDS in sense orientation (salmon `-l A --skipQuant`), nf-core/rnaseq's thresholds (0.8 / 0.1,
    `--stranded_threshold` / `--unstranded_threshold`); undetermined or < 1,000 pairs -> unstranded with a warning.
    rnaSPAdes of the group waits for it (no wall-time cost on the runner, where the two assemblies already run one after
    the other). Only for groups that assemble their metatranscriptome. Prototype: HumanGut 96.8% antisense of 95,298
    pairs -> reverse, Medium20 50.0% -> unstranded, 18 s each.
  - The salmon library type comes from the column. A mismatch with salmon's detected type is a warning in the report.
- [x] **Co-assembly:** per group and type, `cat/fastq` concatenates the reads into one PE library. The stock nf-core
      SPADES module then runs metaSPAdes or rnaSPAdes. SPAdes `--memory` comes from `task.memory`, with a
      retry-with-more-memory strategy, and the run summary warns when a group's read-pair total is large.
  - One catalogue per group.
  - **Every** metaT sample is quantified → `counts.tsv` + `tpm.tsv` (issue #6, B1–B3).
- [x] Drop `--yaml` (E4) and `--sam` (C10).
- [x] The shortcut flags (D10) build a one-group samplesheet, saved to `pipeline_info/samplesheet.generated.csv`.

### 1c. Modules — done (2026-11-29); fastp not added yet (O8)

- [x] nf-core modules:
  - `fastqc`, `fastp` (O8), `cat/fastq`, `spades` (4.x);
  - `minimap2/align`: keep `-Y`, or count hard clips when projecting supplementary alignments;
  - `samtools/*`;
  - **`pyrodigal`** (`-p meta`; GFF seqids = contig IDs, no 37-char limit, C1);
  - `transdecoder/*` (the module pins 5.7.1 and handles its nested output, so E1 is fixed) **or** `pyrodigal` for
    transcript ORFs (O2);
  - `salmon/index` + `salmon/quant`, `multiqc`.
- [x] Salmon specifics:
  - never pass a genome to `SALMON_INDEX` (it becomes decoys and steals reads overhanging CDS ends);
  - `SALMON_QUANT` always passes `--geneMap`, so supply a tx2gene file (catalogue entry → itself, or → cluster);
  - pin the version: salmon 2.x releases often and each release notes that results change. A module bump is a
    re-benchmarking PR.
- [x] Local modules:
  - `MMSEQS_EASYLINCLUST` (no nf-core module exists; offer it upstream);
  - `EXTRACT_TRANSCRIPTS` (= correction, 1d);
  - `BUILD_CATALOGUE` (clustering + provenance table);
  - `MERGE_COUNTS`.
- [x] Python helpers (pytest: `tests/python`, 32 tests): one small, typed, pytest-covered module set (`bin/metagt_*.py` or a tiny package with its own
      container). Must work with any FASTA header style (C4). New code under the repo's MIT license; don't carry over
      v1's "Saint Petersburg State University, All Rights Reserved" header.
- [x] Synthetic cases rebuilt with real coding sequences in `tests/python/test_extract.py` (hand-built alignments; supersedes `.claude/tools/correction_cases.py`): ATG + sense codons +
      stop (reverse-complemented for − genes), and planted ≥ 150 aa ORFs in novel tails. Without that, translation and
      ORF-calling assertions can't work. New cases:
  - contig-edge partial gene (T12);
  - coverage exactly at the threshold;
  - non-SPAdes headers;
  - antisense transcript;
  - transcript split across contigs;
  - rRNA-like region;
  - empty input.

### 1d. Transcript extraction = correction (D13) — implemented (2026-11-29); defaults pending O2–O7

Each rule is backed by a synthetic case in the unit tests.

- [x] **CDS coverage** (C3, P1).
  - One pass over the BAM per contig; coverage from CIGAR M/=/X blocks (`get_blocks()`).
  - Correct 1-based inclusive boundaries (fully covered = 1.0).
  - Alignment filters: primary/supplementary only, `aln_min_identity` (from NM), `aln_min_mapq`, `aln_min_len` (O6).
    The T6 case (88% homolog) must be configurable to reject.
  - For stranded groups: sense alignments only.
  - Genome loaded once; GFF parsed directly (no SQLite). Target: minutes on Complex32 (P1 shows this is realistic).
- [x] **Selection:** CDS with union coverage ≥ `cds_min_coverage` (default 0.5 as in the paper; O3) (H1, C7).
      Fragmented, partial and over-extended transcripts yield the genomic CDS.
- [x] **Partial metaG CDS at contig edges.** Applies to genes flagged partial, or missing a start/stop at a contig end.
      If an aligned transcript extends past the contig end by ≥ `min_unexplained_len`, ORF-call the transcript. Keep the
      transcript ORF if it contains the CDS projection and is longer (label `metaT_ORF_extends_metaG`). Case T12.
- [x] **Orientation** (C13): every CDS in coding orientation. Assert by translation (no internal stops) in tests.
- [x] **Per-segment transcript accounting** (C2, H3). Project each primary/supplementary alignment onto forward
      transcript coordinates (count hard clips; flip reverse-strand alignments). Every transcript base is then one of:
  - (a) _explained_: aligned inside a selected CDS;
  - (b) _metaG-aligned, unexplained_: a below-threshold CDS, intergenic sequence or an rRNA/ncRNA locus;
  - (c) _metaG-absent_: soft-clipped tails and fully unaligned transcripts.

  Only (c) segments ≥ `min_unexplained_len` (default 300 nt, O6) go to ORF calling. This is the paper's
  unaligned-only rule applied per segment, and it fixes T9. (b) is logged in the provenance table and dropped by
  default; `--orf_metag_unexplained` restores v1-like behaviour for benchmarking. Expected: T4 yields gene2 and does
  not ORF-call gene3's segment; T9 ORF-calls its 899 bp tail. (v1's "unused" rule, a superset of (b) + (c), is what
  inflated v1's ORF count: baseline-v1.md.)

- [x] **Transcript filters** (C4): length from the sequence; coverage filter optional (SPAdes header if present);
      params `min_transcript_len`, `min_transcript_cov`.
- [x] **ORF calling** on (c) segments (C5): `TransDecoder.Predict` or pyrodigal (O2). Stranded groups: transcript strand
      only. Handle empty input.
- [x] **Catalogue and outputs** (H4, C8, F7).
  - Cluster the metaG CDS first, then add only ORFs that match no CDS, so metaG CDS are the preferred
    representatives (linclust would otherwise keep the longest member, e.g. a read-through ORF) (O5).
  - IDs: metaG CDS keep the gene-caller ID; ORFs are `<transcript>.orfN`.
  - Per group: `catalogue.fna`, `catalogue.faa`, and `catalogue.tsv` (label `metaG_CDS` / `metaT_ORF` /
    `metaT_ORF_extends_metaG`, source contig/sample, covered fraction, supporting transcripts, cluster members).
  - A MultiQC custom table with catalogue composition and assembly stats.
  - Option to exclude the metaT-ORF branch (paper feature).
- [x] **Quantification** (C6, D11): salmon against the catalogue; per-sample `quant.sf` → merged `counts.tsv`
      (NumReads) and `tpm.tsv`. Document that TPM is unreliable for entries shorter than the fragment length.
  - Report per sample: mapping rate, orphan count, detected library type, reads on short entries.
  - Compare with the v1 kallisto pseudoalignment rate (from the baseline work dirs) and with the featureCounts-
    assigned fraction (HumanGut 30.2%, Rumen 26.7%).
  - Try CDS ± flanks only if the salmon mapping rate stays below ~0.8 × the featureCounts-assigned fraction.
- [x] minimap2 preset (C9, O4): **`-x asm10 -s 40`** (decided 2026-12-30; [benchmark-v2.md](benchmark-v2.md),
      "Experiment O4"). The old `metaT/gene_cov/minimap` experiment had only four Simple7 SAM files, no analysis.

### 1e. Docs and release

- [x] README usage, `docs/usage.md`, `docs/output.md` (2026-11-29).
- [x] Migration note `docs/migration.md` (F1, F2, F5, D22), with a v1 → v2 mapping table and the **C13 advisory** (repair recipe tested on the v1 Simple7 catalogue: reverse-only 38.8% → 0%). The table covers:
  - input flags → samplesheet (or the D10 shortcut flags);
  - `--gff` → the `gff` column;
  - `--sam` and `--yaml` removed;
  - `--threshold` (never wired, effectively 0.25) → `--cds_min_coverage` (default 0.5: fewer metaG CDS);
  - `--cluster_idy` → its new name;
  - single-end input not supported (D15);
  - output paths;
  - all CDS now in coding orientation.

  The advisory gives the fix recipe for v1 catalogues (reverse-complement CDS from minus-strand features) and the
  v1 run recipe (Nextflow ≤ 25.04 + `tests/baseline_v1/v1_overrides.config`).

- [x] CITATIONS.md + `assets/methods_description_template.yml`: every tool (SPAdes, pyrodigal, minimap2, samtools,
      TransDecoder/pyrodigal, MMseqs2, salmon, fastp, FastQC, MultiQC) and the Zenodo simulation dataset.
- [x] CHANGELOG with the benchmark table vs v1 and the paper (2026-12-31); version bumped to 2.0.0 with
      `nf-core pipelines bump-version` (README note updated, nf-test snapshots carry `v2.0.0`).
- [ ] Release date in the CHANGELOG heading; merge into `main`; tag (nf-core's MultiQC link expects `2.0.0`, no
      `v`); GitHub release with the v1 advisory; Zenodo DOI (README badge still `zenodo.XXXXXXX`).
- [x] Hosted CI on the draft release PR #8 (dev → main, 2026-12-29): nf-test passes with docker, singularity and conda
      on Nextflow 25.10.4 and 26.12.0-edge; download test passes; release lint failed only on `2.0.0dev` (fixed by
      the bump to 2.0.0). Notes: multithreaded pyrodigal numbers sequences in completion order (`seqnum`/FAA `ID=` vary, gene
      calls identical), so its raw faa/gff are out of the snapshot; helper modules pin python 3.9.5 to match their
      container.
- [ ] Reply to and close issues #3, #5, #6, #7.

### Benchmarking v2 (D21)

- [ ] Run v2 end-to-end on Simple7 / Medium20 / Complex32, HumanGut and Rumen (plus the replacement mock, O10) with
      `metagt_eval.py`. Pass presets explicitly: capture `map-pb`; misassembly `map-pb --min-gap 1000`.
- [ ] Report next to [baseline-v1.md](baseline-v1.md):
  - capture and #unaligned; misassemblies;
  - reverse-only (expected 0 among metaG CDS);
  - quant Spearman all/detected, plus a cluster-level variant (truth counts summed per catalogue entry), because
    strain copies collapse into one entry;
  - real-data ρ vs featureCounts **with `common_ids`** (catalogue IDs must match the GFF IDs), plus ρ over all GFF
    CDS with ≥ 10 reads, and the salmon mapping rate;
  - CPU-hours and peak memory from `trace.txt`, excluding downloads.
- [ ] Review the numbers with the maintainer and set the Tier-3 thresholds. testing.md configs get two blocks:
      `baselines:` (± drift detection) and `acceptance:` (one-sided min/max, release-blocking).
- [ ] Multi-sample checks. Every benchmark dataset is single-sample, so co-assembly and the count matrix need their
      own tests:
  - CI subset: S2 drawn with per-gene skew; assert S1 estimates correlate better with S1 truth than with S2 truth
    (catches sample swaps and double quantification, B1/B2); a second group from another replicon window.
    Done 2026-12-31 in `tests/provided_assemblies.nf.test` (counts vs truth: L1 error ≤ 2% per sample, ≥ 30% when
    swapped; 0 / 58% on the test data); the second group uses the same window (`tests/two_groups.nf.test`).
  - Tier 3: a multi-sample real dataset, e.g. several paired MGX/MTX time points of one HMP2 subject.

## nf-core inclusion (D8): implications and checklist

Developed under `ablab/metaGT` to nf-core standards; transferred to the nf-core org after acceptance.

- [ ] **Propose after a working v2 alpha (D19)**, with v2 benchmark numbers (proposals repo issue + `#new-pipelines`
      Slack). Lead with the niche: metagenome-guided correction. Risk: nf-core may ask for changes or a merge into
      nf-core/metatdenovo. Mitigation: nf-core standards from day one; correction/catalogue logic in self-contained
      modules/subworkflow so it could be ported into metatdenovo if required.
- [x] Template with nf-core features (`nf-core pipelines create`, name `metagt`), lint clean, TEMPLATE-branch syncs.
      On transfer: set `is_nfcore: true` and re-sync.
- [x] License MIT. Contributors with ORCIDs in the manifest; credits in `CITATIONS.md` and README.
- [ ] Use **nf-core/modules** wherever they exist (spades, pyrodigal, salmon, minimap2, samtools, fastp, fastqc,
      multiqc, cat/fastq, transdecoder). Contribute generic new ones upstream (`mmseqs/easylinclust`). Keep metaGT-specific
      logic as local modules with Seqera containers (D2).
- [x] Test data: in the repo, `assets/test/` (5.7 MB, decided 2026-12-29); on transfer possibly
      nf-core/test-datasets (branch `metagt`). `test_full` runs on the `metagt` runner before transfer (Zenodo blocks
      automated downloads), then ask nf-core for an S3 copy.
- [ ] Docs in nf-core format: `docs/usage.md`, `docs/output.md`, schema-driven parameter docs, MultiQC report.
- [ ] Review risks:
  - **Shortcut flags (D10):** kept; if nf-core review objects, remove them and point to the samplesheet (plus a
    small generator script).
  - **Self-hosted regression CI** (testing.md Tier 2/3) can't run in the nf-core org on the `/abga` runner. It stays
    in the `ablab` fork/mirror. nf-core CI = lint + nf-test on hosted runners + AWS `test_full`.

## Phase 2: v2.x follow-ups

- [ ] **Benchmark the defaults that v2.0.0 ships untested** (open decisions, kept on 2026-12-30): MMseqs2
      identity/coverage (O5), alignment filters and `min_unexplained_len` (O6), salmon soft-clipping (O7), fastp, metaSPAdes
      error correction and metaSPAdes `--frugal` (O8), rRNA removal (O9), the ORF caller on metaG-absent segments
      (TransDecoder vs pyrodigal/Bakta, O2), and an alignment identity filter that counts
      mismatches only, alone or on top of `asm10 -s 40` (O4/O6). Each is one arm on the benchmark datasets; the full-size
      tests show the effect of a change.
- [ ] **Bakta with all prediction types** (CDS, sORF, rRNA, tRNA, ncRNA, …) instead of CDS only, so transcripts
      covering non-coding loci also yield the proper genomic feature. Adds product names to the catalogue. Brings back
      the DB handling (D16/D20; Zenodo blocks bots, so document the Giessen S3 mirror) and the metagenome-scale runtime
      questions: no skip for the expert systems, and GenBank output always written by the nf-core module (compare P4).
- [ ] Single-end and mixed SE/PE reads; MEGAHIT, also for very large groups (revisit D15).
- [ ] Hybrid / long-read assembly (issue #1), using the ONT/PacBio sets of the lab sims.
- [ ] Catalogue functional annotation (eggNOG-mapper / InterProScan; cf. `metaT/interpro/`).
- [ ] RNA-side consensus for divergent strains (Base7_mut/Base20_mut).
- [ ] Eukaryote support explicitly out of scope unless requested (C12).

---

## Open decisions

Each is settled by an experiment during Phase 1 and justified in the CHANGELOG (CLAUDE.md convention).

| ID  | Question                                                                                                                                                       | Settled by                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         |
| --- | -------------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| O2  | ORF caller on metaG-absent segments: TransDecoder.Predict vs pyrodigal                                                                                         | precision/capture on the sims; ORF count on HumanGut/Rumen **Kept for v2.0.0 (2026-12-30): TransDecoder.LongOrfs + Predict (`--single_best_only --no_refine_starts`); pyrodigal (or Bakta) on the segments untested; revisit in v2.x.**                                                                                                                                                                                                                                                                                                                                                                            |
| O3  | `cds_min_coverage` default: 0.5 (paper) vs 0.25 (v1)                                                                                                           | capture vs #unaligned on the sims (v1 gave ~2 pt more at 0.25) **Decided (2026-12-30): 0.5** (paper default).                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                      |
| O4  | minimap2 preset for transcripts → contigs (C9)                                                                                                                 | the existing `metaT/gene_cov/minimap` experiment **Decided (2026-12-30): `-x asm10 -s 40`** (benchmark-v2.md, Experiment O4).                                                                                                                                                                                                                                                                                                                                                                                                                                                                                      |
| O5  | MMseqs2 identity/coverage and the representative rule                                                                                                          | duplicates vs merged paralogs/strains on Complex32 **Kept for v2.0.0 (2026-12-30): 0.9 identity, 0.8 coverage; revisit in v2.x.**                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  |
| O6  | Alignment filter defaults (identity, MAPQ, length) and `min_unexplained_len`                                                                                   | synthetic cases (T6) + sims **Kept for v2.0.0 (2026-12-30): filters off, `min_unexplained_len` 300; revisit in v2.x.** The O4 benchmark tried `--aln_min_identity 0.95`: best arm on Complex32, but it removed 3/4 of the HumanGut metaG CDS (it counts indels); a mismatch-only identity filter is a v2.x candidate.                                                                                                                                                                                                                                                                                              |
| O7  | salmon `--softclipOverhangs` vs `--softclip`                                                                                                                   | mapping rate and ρ on HumanGut/Rumen, truth ρ on sims **Kept for v2.0.0 (2026-12-30): `--softclipOverhangs`; revisit in v2.x.**                                                                                                                                                                                                                                                                                                                                                                                                                                                                                    |
| O8  | Preprocessing: fastp on by default? metaSPAdes `--only-assembler` (v1) vs error correction                                                                     | assembly + capture on the sims, runtime **Kept for v2.0.0 (2026-12-30): no fastp, metaSPAdes `--only-assembler`; revisit in v2.x, including metaSPAdes `--frugal`** (SPAdes 4.3.0; cheaper, and the metagenome assembly only has to supply contigs and CDS).                                                                                                                                                                                                                                                                                                                                                       |
| O9  | rRNA in metaT: optional SortMeRNA (`--remove_rrna`, as in nf-core/metatdenovo), off by default                                                                 | salmon reads on rRNA-derived entries, real data **Kept for v2.0.0 (2026-12-30): no rRNA removal; revisit in v2.x.**                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                |
| O11 | Partial genes at contig edges: pyrodigal default (partial genes + contig-edge rule) vs closed ends (`-c`, as Prokka in v1) vs a minimum length for partial CDS | Tested (benchmark-v2.md, "Experiment O11"): `-c` matches v1 on real data (ρ 0.957 / 0.978) and halves sim misassemblies, but loses ~4 pts capture and drops sim Spearman to v1 level (0.832 vs 0.927 Medium20). Middle ground tested (e1b6995): `--min_partial_cds_len 500 --orf_short_partial` keeps sim capture and Spearman at the default, cuts #unaligned 8–19% and misassemblies 22–30% (not to `-c` level: misassemblies are not concentrated in short partial CDS), real ρ 0.904 / 0.959. **Decided (2026-12-16): partial genes + filter on by default** (`--min_partial_cds_len 500 --orf_short_partial`) |
| O10 | Replacement mock community (paired-end metaG + metaT with known genomes)                                                                                       | the maintainer's choice                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                            |

## Review log (2026-11-29)

An independent agent reviewed the plan against bugs.md, baseline-v1.md, testing.md, test-data.md, the v1 code and the
current nf-core modules. Claude spot-checked the key claims (paper-code history, evaluator defaults, the MEGAHIT and
salmon modules) and they held.

- **Adopted:**
  - per-segment ORF rule (c)-only (it was a superset of v1's "unused" rule);
  - contig-edge partial CDS rule;
  - strandedness column;
  - explicit samplesheet rules (B7, B8, C10, C11, uncompressed FASTQ);
  - module realities (`cat/fastq` concatenation, local easylinclust, salmon without decoys + tx2gene + pinned version,
    minimap2 hard clips);
  - quantification metrics;
  - multi-sample tests;
  - corrected paper-code history (bugs.md §H, tag `paper-2022`);
  - outputs/IDs and the representative rule;
  - synthetic cases with real ORFs;
  - CITATIONS and the license header;
  - pinned 26.10 in CI;
  - test-data hosting;
  - `baselines` vs `acceptance` blocks;
  - open decisions O2–O10;
  - bug IDs P1–P4.
- **Resolved by the maintainer:**
  - D3 → pyrodigal now, Bakta with all prediction types later;
  - D15 → paired-end only;
  - D12 → Mock16 dropped;
  - D21 → no fixed gates, thresholds set after the v2 benchmark;
  - D22 → v1 advisory at the v2 release.
- **Not adopted** (made moot by those decisions):
  - an offline D21 feasibility study, and "mode A/B" gating on fixed vs fresh assemblies;
  - the Bakta-specific mitigations (`--skip-sorf`, contig chunking, a hosted `test_bakta` job, DB simplification),
    which move to Phase 2;
  - patching MEGAHIT for mixed reads.
