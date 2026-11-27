# metaGT — revamp plan

Bug IDs (A1, B2, C13, H2, …) refer to [bugs.md](bugs.md); datasets to [test-data.md](test-data.md).

## Decisions taken (2026-11-27)

| ID | Decision |
|---|---|
| D1 | **Re-scaffold on the current nf-core template** and port the logic. Do not migrate the 2021 tree. |
| R | **No "rescue" release.** Go straight to the fixed algorithm. The old code serves only as a **baseline**. Next release is **v2.0.0** (breaking: CLI, inputs, outputs). |
| D3 | **Bakta replaces Prokka** for metaG annotation. |
| D4 | **Samplesheet input + merged count matrix** across metaT samples. |
| D9 | **Co-assembly** when a group has multiple samples (metaG reads together, metaT reads together). |
| D5 | Benchmarks = the paper's datasets. Simulated sets come from the **lab copy on `/abga`** (identical to Zenodo 10.5281/zenodo.7152149; no download needed). Real Mock16, HumanGut and Rumen come from SRA. |
| D12 | Real-data validation (operon/UTR realism the CDS-only sims lack) = Mock16, HumanGut, Rumen. |
| D13 | **"Transcript correction" = proper CDS extraction** for transcripts covering a gene partially, in several fragments, or with excess sequence. Implement it in the transcript-extraction step, fixing the defects found in the synthetic check (bugs.md §H). No RNA-consensus step is planned. |
| D14 | The SRA IDs are right: the paper's "SnailGut" is **bovine rumen** (PRJNA448333). Called **Rumen** in our benchmarks. |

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

- [ ] Tag `70395bb` → `v1.0.0` / `paper-2022`; create the `legacy-v1` branch. Add a README note that v1 needs
      Nextflow ≤ 25.04 and TransDecoder ≤ 5.5.0 (E1).
- [ ] **Real data download** (lab benchmark dir): SRA Mock16 (SRR10175826/SRR10175815; effectively single-end 75 bp),
      HumanGut (SRR5947833/SRR5947907), Rumen (SRR8397925/SRR8416101) via `fasterq-dump`. Locate the
      **Mock16 reference genomes** (Ternus et al. 2021 / PRJNA573690).
- [ ] **Baseline runs** of the old code (Nextflow 25.04 + overrides: TransDecoder 5.5.0, a kallisto that runs on AVX2)
      on Simple7/Medium20/Complex32 (`/abga` base7/base20/complex35), HumanGut and Rumen. Mock16 cannot run (single-end).
      Run both current `main` (0.25) and `--threshold 0.5` by patching a scratch copy. Record the paper metrics
      (captured ≥ 95% single alignment, unaligned, misassemblies), catalogue precision, kallisto correlation,
      runtime and memory. **Compare against paper Table 2.**
- [ ] **Benchmark kit** (`benchmark/` in the new repo, not shipped in the pipeline). It follows the paper protocol
      (test-data.md §Evaluation): truth builders (expressed genes from RSEM TPM; counts from read names), the
      captured-transcripts metric at 95%, the genomic misassembly check, rnaQUAST, CDS completeness for real data,
      quantification correlation (truth for sims; Spearman vs Prodigal+featureCounts for real data). Also a
      **strand-aware check**: catalogue CDS must translate without internal stops (catches C13-type bugs).
- [ ] **CI dataset**: cut from `/abga` base7/Base7_2 (identical to Zenodo Simple7; cite Zenodo for provenance):
      1–2 small replicons, reads selected by read name, ~20–30× metaG, two disjoint metaT read subsets = 2 samples,
      plus a tiny **single-end** variant. A few MB, committed under `assets/test/` (or a GitHub release asset).
      Include truth GFF and counts so CI can assert sanity thresholds.

## Phase 1: metaGT v2.0.0 on the nf-core template

### 1a. Skeleton
- [ ] `nf-core pipelines create` (custom prefix `ablab`, no nf-core branding/igenomes), on the latest template.
- [ ] nf-schema (validation, `--help`, summary, samplesheet), `resourceLimits`, `conf/modules.config`, process labels,
      topic-channel `versions`, MultiQC, nf-test, GitHub Actions (lint + nf-test on the latest two stable NF
      lines, currently 25.10.x and 26.10.x; conda + docker + singularity). Covers A1–A8, E2, E5, F3, F6.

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
      **MEGAHIT** (→ D15). rnaSPAdes `-s` for SE metaT; kallisto/salmon SE mode with fragment-length params (B6).
- [ ] Drop `--yaml` (E4). Optional `--genome/--transcriptome/--reads` shortcuts → **D10**.

### 1c. Modules
- [ ] nf-core modules: `fastqc`, `fastp`, `spades` (4.x; `-m` from `task.memory`), `minimap2/align`, `samtools/*`,
      **`bakta/bakta` + `bakta/baktadbdownload`**, `mmseqs/*` (or local easy-linclust), `transdecoder/*` or
      `pyrodigal` for transcripts, `kallisto/*` or `salmon/*` (→ D11), `multiqc`.
- [ ] **Bakta specifics** (v1.12.x): run with `--meta` (metagenome CDS prediction) and **`--keep-contig-headers`**,
      so the GFF seqids stay identical to the contig IDs in the BAM. Verify Bakta's default renaming on a real run.
      DB via `--bakta_db` param (DB v6.0: `light` 1.3 GB zipped / 3.9 GB unpacked; `full` 30 / 84 GB) with an optional
      download step. Skip features we don't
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
- [ ] **Per-segment transcript accounting** (C2): track which *query intervals* of each transcript are explained
      by selected CDS. Unexplained intervals ≥ `min_unexplained_len` go to ORF calling: uncovered genes in operon
      transcripts (T4 case), novel/soft-clipped tails (T9 case), plus fully unaligned transcripts (H3: as in the paper).
- [ ] **Transcript filters** (C4): length from the sequence; coverage filter optional (SPAdes header if present);
      params `min_transcript_len`, `min_transcript_cov`.
- [ ] **ORF calling on unexplained sequence** (C5): `TransDecoder.Predict` or pyrodigal (meta). Pick by benchmark
      precision. Handle empty input.
- [ ] **Labels and provenance** (H4, C8): every catalogue entry tagged `metaG_CDS` (with covered fraction and
      supporting transcripts) or `metaT_ORF`. Keep the MMseqs2 membership → `catalogue.tsv`. Option to exclude the
      metaT-ORF branch (paper feature).
- [ ] **Quantification** (C6) → D11: kallisto vs salmon; CDS vs CDS ± flanks; judged on truth correlation (sims)
      and Spearman vs featureCounts (HumanGut, Rumen).
- [ ] minimap2 preset (C9): reuse the `metaT/gene_cov/minimap` experiment.

### 1e. Docs and release
- [ ] README (`nextflow run ablab/metaGT -r 2.0.0 -profile docker --input samplesheet.csv`), `docs/usage.md`,
      `docs/output.md`, a v1 → v2 migration note (F1, F2, F5). Document Bakta DB setup.
- [ ] CHANGELOG with the benchmark table vs v1 and paper; tag v2.0.0; GitHub release; Zenodo DOI for the software.
- [ ] Reply to and close issues #3, #5, #6, #7.

**Acceptance for v2.0.0:** CI green (NF 25.10 + 26.10; conda/docker/singularity). On Simple7/Medium20/Complex32:
captured transcripts (95% single alignment) ≥ paper Table 2 MetaGT values (79.0 / 59.4 / 58.7%) and ≥ baseline;
genomic misassemblies not worse than Table 2; higher precision than baseline; all catalogue CDS in coding
orientation. The count matrix correlates with truth for all samples. Mock16 (single-end), HumanGut and Rumen run
end-to-end, with completeness ≥ paper and Rumen/HumanGut Spearman vs featureCounts ≥ 0.98. Runtime ≤ baseline.

## Phase 2: v2.x follow-ups
- [ ] Hybrid / long-read assembly (issue #1), using the ONT/PacBio sets of the lab sims.
- [ ] Catalogue functional annotation beyond Bakta products (eggNOG-mapper / InterProScan; cf. `metaT/interpro/`).
- [ ] Explore RNA-side consensus for divergent strains using Base7_mut/Base20_mut (not planned for v2.0).
- [ ] Eukaryote support explicitly out of scope unless requested (C12).

---

## Open decisions

| ID | Question | Recommendation |
|---|---|---|
| D2 | Containers: biocontainers per tool vs Wave/Seqera-built from module env files | nf-core module defaults (biocontainers); Wave or mulled image only for the Python helpers |
| D8 | Scope / positioning vs nf-core/metatdenovo | Prokaryote-focused "metagenome-guided" pipeline, stated explicitly |
| D10 | Keep `--genome/--transcriptome/--reads` shortcuts besides `--input`? | Yes, thin wrappers building a one-group samplesheet (eases v1 → v2 migration) |
| D11 | Quantifier: kallisto vs salmon; CDS vs CDS ± flanks | Decide by benchmark |
| D15 | metaG assembler policy, given metaSPAdes = one PE library only | metaSPAdes on concatenated PE reads by default; **MEGAHIT automatically for SE/mixed groups** (Mock16) and optionally for very large groups |
| D16 | Bakta DB default: `light` vs `full` | `light` as the documented default. CDS prediction is Pyrodigal and DB-independent; `light` keeps all non-coding features and annotates CDS only at UniRef50-cluster level (sORF reporting may differ). `full` optional. |
