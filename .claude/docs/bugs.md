# metaGT — bugs, flaws and GitHub issues

Audit of commit `70395bb` (2026-11-27). Code reading, plus `nextflow lint` (NF 26.10.7),
`-preview` runs on NF 25.10.9 / 26.10.7, and real `-profile test,conda` runs on NF 25.04.4 with
overrides (see §Test log at the bottom).

Severity: 🔴 blocker (cannot run / silently wrong results) · 🟠 major (wrong or lossy for realistic
inputs) · 🟡 minor (robustness, performance, UX) · ⚪ cleanup.
Evidence: **[run]** reproduced in a test run · **[lint]** reported by `nextflow lint` · **[src]** verified
in tool source code · **[code]** from reading the code (not executed).

---

## A. Nextflow compatibility / runtime

| ID | Sev | Problem | Where | Evidence |
|---|---|---|---|---|
| A1 | 🔴 | Dead DSL1 process `get_software_versions` uses `file ... into ch`. On NF ≥ 25.10 the script dies before anything runs: `Cannot invoke method into() on null object`. It also calls `abricate` and `scrape_software_versions.py`, neither of which exists, and labels the mmseqs version `v_varscan`. **This is GitHub issue #7.** | main.nf:82-101 | [run] NF 25.10.9 preview; issue #7 screenshot |
| A2 | 🔴 | Strict syntax, the default parser on NF 26.x: 55 errors in 16 files. Config: `def check_max` → parse error at nextflow.config:157; `check_max` in base.config; try/catch `includeConfig`. Modules: top-level `params.options=…; options=initOptions()` statements, `addParams` includes, `for` loops in the 3 copies of `functions.nf`, `if` around the `container` directive (spades/fastqc), `publishDir` inside the `output:` block (mmseqs.nf:18), duplicate `meta` inputs. | everywhere | [lint] [run] NF 26.10.7 |
| A3 | 🔴 | `onComplete` calls an undefined `checkHostname()` whenever a run fails. The user sees a second, confusing error (`Unknown method invocation checkHostname`) after the real one. Seen in issue #3. | main.nf:270 | [run] |
| A4 | 🟡 | `sendmail_template.txt` embeds `assets/metaGT_logo.png`, which does not exist; the asset is `nf-core-graphamr_logo.png`. Groovy's `Writable.toString()` swallows the IOException, so with `--email` the HTML mail body is silently `null`. Also `throw GroovyException(...)` is missing `new`. | main.nf:226-243, assets/ | [code]; run shows no crash |
| A5 | 🟡 | `exit 1, "…"` inside `workflow {}` is deprecated; use `error()`. | main.nf:129,146 | [code] |
| A6 | 🟡 | nf-core institutional configs are fetched from GitHub on every launch (warning offline; try/catch not allowed in strict config). | nextflow.config:54-58 | [code] |
| A7 | 🟡 | `manifest.nextflowVersion = '>=20.04.0'` is false. Works only on ~22.10–25.04. | nextflow.config:151 | [run] |
| A8 | 🟡 | AWS Batch block references undeclared `params.awsqueue/awsregion/awscli`. `params.enable_conda` is obsolete. | main.nf:37-45,64-68 | [code] |

## B. Channel logic / multi-sample behaviour

| ID | Sev | Problem | Where | Evidence |
|---|---|---|---|---|
| B1 | 🔴 | **Independent queue channels are zipped by arrival order.** `MINIMAP2(ch_genome, ch_transcriptome)` and `COVERED_CDS(bam, gff, genome, transcriptome)` pair the i-th element of each channel. Arrival order is nondeterministic, and the shortest channel silently truncates the run. With `--genome '*.fa'` (several MAGs, **issue #5**) and one transcriptome, PROKKA runs on all MAGs but MINIMAP2/COVERED_CDS process one random MAG. Several read pairs per side get arbitrary DNA↔RNA pairing. | main.nf:115-170 | [code] + toy channel test |
| B2 | 🔴 | `KALLISTO_QUANT(KALLISTO_INDEX.out.index, input_rna_reads)`: the index is a single-item **queue** channel, so only **one** RNA sample is quantified and the rest are dropped silently. | main.nf:172-175 | [run] 2 samples given, 1 KALLISTO_QUANT task (sampleB) |
| B3 | 🟠 | Publish collisions: kallisto writes a fixed `abudance.tsv` (typo, no sample id) into `kallisto/`. DNA and RNA SPAdes/FastQC share `spades/` and `fastqc/` with `{id}` from the pair key (e.g. `sample_R{1,2}` in two dirs → same id → overwritten). COVERED_CDS writes a fixed `unaligned.transcripts.fasta`. | kallisto.nf:40-48, saveFiles() | [run] (kallisto) / [code] |
| B4 | 🟠 | `COVERED_CDS` declares `val(meta)` four times; the last (the transcriptome's) wins, so outputs are named after the transcriptome. Strict-syntax error. | covered_cds.nf:16-19 | [run] tag `COVERED_CDS (transcriptome)`, [lint] |
| B5 | 🟠 | No merged abundance matrix across samples (asked in **issue #6**). | — | — |
| B6 | 🟠 | Single-end reads are accepted but broken. `meta.single_end` is never set, so the `!meta.single_end` filter in both subworkflows passes everything. SPAdes then gets `-2 null`, and kallisto lacks `--single -l -s`. | main.nf:117,135; subworkflows; kallisto.nf:44 | [code] |
| B7 | 🟡 | Inconsistent precedence: `--transcriptome` beats `--rna_reads`, but `--dna_reads` beats `--genome`. A provided `--genome` is ignored if reads are also given. | main.nf:120-147 | [code] |
| B8 | 🟡 | The empty-assembly filter (`ch_scaffolds`) is computed but the unfiltered channel is emitted, in both subworkflows. | assembly_*.nf:18-25 | [code] |
| B9 | 🟡 | FASTQC symlinks inputs as `${prefix}_{1,2}.fastq.gz` regardless of compression, so FastQC fails on **uncompressed** FASTQ. In v1 this failure stops the whole pipeline (`errorStrategy` 'finish'). | fastqc/main.nf:41-43 | [run] Simple7 baseline: metaG `.fastq` failed, metaT `.fq.gz` passed |

## C. Algorithm / scientific correctness

| ID | Sev | Problem | Where | Evidence |
|---|---|---|---|---|
| C1 | 🟠 | **PROKKA aborts on contig IDs > 37 chars** ("Please rename your contigs OR try --centre X --compliant"). Real metaSPAdes IDs reach that easily, e.g. `NODE_1234567_length_12345_cov_12.34567` is 38. The suggested `--centre/--compliant` renames contigs, which breaks the GFF↔BAM seqid link. Prokka is also unmaintained since 2020, and the bioconda solve gives **Prokka 1.13** because of the `blast=2.9` pin. The pipeline only needs CDS coordinates, so (py)Prodigal `-p meta` is enough. **Hit on Rumen**: 35 of 338,076 metaSPAdes 3.15.0 scaffold IDs exceed 37 chars (coverage ≥ 1000, e.g. `NODE_14726_length_2768_cov_1123.502764`), so v1 aborts at PROKKA. | prokka.nf | [src] prokka:448-450 in env; [run] v1.13; [run] Rumen baseline |
| C2 | 🟠 | **"Used transcript" rule discards sequence.** A transcript counts as *used* if **any** of its alignments overlaps a covered CDS, even by 1 bp. It is then excluded from ORF calling in full, including parts that did not align (contig ends, fragmented metaG, polycistronic mRNA). | extract_covered_cds.py:24-25,61-63; extract_unused.py | [run] toy data: `NODE_2730` (2358 bp) aligns only ~740 bp (`1155S698M4I42M459S`); the other ~1.6 kb is lost |
| C3 | 🟠 | Crude coverage: counts secondary/supplementary alignments, no MAPQ / identity / aligned-length filter, uses the reference span (deletions and gaps count as covered). Off-by-one: when an alignment runs past the CDS end, the last CDS base is never counted (`covered_end = min(ref_end+1, end)`, then `range(start, covered_end)`). | extract_covered_cds.py:20-33 | [code] |
| C4 | 🟠 | `extract_unused.py` parses SPAdes headers (`id.split('_')[3]` length, `[5]` coverage) and raises IndexError/ValueError on any other assembler (Trinity, MEGAHIT, renamed). That breaks `--transcriptome` for non-SPAdes assemblies. The filters (len ≥ 300, cov ≥ 1) are hard-coded and apply only to the ORF branch, not to transcripts used as coverage evidence. | extract_unused.py:13 | [code] |
| C5 | 🟠 | TransDecoder runs **LongOrfs only**, with no Predict step. Every ORF ≥ 100 aa in any frame on both strands goes into the catalogue, including overlapping and antisense ones. With an empty "unused" set, TransDecoder likely errors (edge case). | transdecoder.nf | [run] toy: transcript gives `.p1` and `.p2` |
| C6 | 🟠 | **CDS-only quantification loses reads.** The kallisto reference holds only CDS and ORFs. Fragments from UTRs/intergenic regions, from transcripts without long ORFs, and from the discarded parts of "used" transcripts have nowhere to go. Paired fragments longer than a short CDS cannot pseudoalign at all. | design | [run] toy: 32% pseudoaligned; a 129-bp CDS from a highly covered transcript got 0 reads |
| C7 | 🟡 | `params.threshold` (undeclared) is read into a misspelled local `treshhold`, which is never passed to the script. The coverage threshold is effectively hard-coded to 0.25. | covered_cds.nf:29 | [run] "undefined parameter threshold" warning |
| C8 | 🟡 | MMseqs2: nucleotide linclust at 90% id, `-c` left at default 0.8 with `--cov-mode 1`. The cluster membership TSV is discarded, so there is no provenance (metaG vs metaT origin, members). `params.prefix` is undeclared. | mmseqs.nf | [code] [run] |
| C9 | 🟡 | minimap2 runs with no `-x` preset. Whether `asm20`, `splice` or the defaults fit transcript-vs-contig alignment is unvalidated. The SAM goes to disk and is sorted single-threaded. | minimap2.nf:30-32 | [code] |
| C10 | 🟡 | `--sam` must actually be a coordinate-sorted **BAM** (`samtools index`, pysam `"rb"`), although the schema says "Alignment SAM file". | main.nf:149; covered_cds.nf:32 | [code] |
| C11 | 🟡 | `--gff`: gffutils `create_db` default merge strategy errors on duplicate IDs (e.g. NCBI multi-segment CDS). seqids must equal the FASTA first-word IDs, and nothing validates that. | extract_covered_cds.py:92 | [code] |
| C12 | 🟡 | Prokaryote-only gene calling. Spliced eukaryotic genes in the metaG are not handled, and README/paper scope is not stated in the docs. | design | — |
| C13 | 🟠 | **Minus-strand CDS are written antisense.** `process_single_gene` sets `use_strand=False` exactly when `g.strand == '-'`, the inverse of the intent, so ~half of the extracted CDS are the reverse complement of the coding sequence. MMseqs2 nt linclust still merges a sequence with its reverse complement (verified, v16), so dedup works. But cluster representatives and singletons stay antisense, which breaks any translation-based use of the catalogue (annotation, protein clustering). Strand-agnostic metrics (minimap2 capture, kallisto) hide it. | extract_covered_cds.py:38-45 | [run] synthetic gene7 (−) == forward genomic slice. **Also in the paper-era output**: 39.1% of the published Simple7 MetaGT catalogue (6,058 / 15,511) translates cleanly only on the reverse strand (`metagt_eval.py frame`). The Dec-2021 code has the same inverted logic (`strand` set once outside the loop, never reset). |

## D. Performance / resources

| ID | Sev | Problem | Where | Evidence |
|---|---|---|---|---|
| D1 | 🟠 | `extract_covered_cds.py` does not scale. **Per CDS** it re-opens the BAM and builds a new `pyfaidx.Fasta` (re-reading the whole `.fai`), which is O(#CDS × #contigs) for real metagenomes. Every Feature is materialised and pickled to a Pool; workers may race creating the `.fai`; the SQLite DB sits on a possibly networked work dir. This explains the hard-coded `time { 40.hour }`. Measured single-worker (baseline, D3 workaround): Simple7 455 contigs × 18.8k CDS → 32 s; Medium20 11.6k × 65.9k → ~1 h; Complex32 30.9k × 88.2k → 4 h 41 min (measured). Rumen (338k scaffolds) extrapolates to 1–2 weeks. **Fix prototype** `tests/baseline_v1/covered_cds_perf.patch` keeps one BAM and one FASTA handle per worker and builds the `.fai` before forking. It is byte-identical on Simple7/Medium20, and with 16 workers Medium20 drops from ~1 h to **6 s**; Rumen takes **36 s**. A real metagenome (Rumen) is far beyond. | extract_covered_cds.py:24,45,55-57 | [src] gffutils feature.py:387-391; [run] baseline traces |
| D3 | 🔴 | **Nondeterministic crash in COVERED_CDS.** Each of the `--threads` pool workers calls `Feature.sequence(fasta_path)`, so each builds a `pyfaidx.Fasta`. The first ones race to *create* `<genome>.fai` while others read it half-written, giving `KeyError: 'NODE_13_… not in Illumina_R.scaffolds.fa'` for a contig that is present (the final `.fai` is complete), or `ValueError: not enough values to unpack (expected 5, got 3)` in pyfaidx `read_fai` (half-written line; Medium20). It never showed on the 2-contig toy data. Baseline workaround: `cpus = 1` for COVERED_CDS. | extract_covered_cds.py:45,54-57 | [run] Simple7 baseline (16 threads, 455 contigs) |
| D4 | 🟠 | **Prokka's `tbl2asn` step does not scale and produces nothing metaGT uses.** On Rumen (338,076 scaffolds, 283,188 CDS), annotation finished in 67 min, then `tbl2asn` (GenBank/Sequin output) ran single-threaded at 100% CPU for 2 h 44 min without writing anything, and was stopped. metaGT only reads the GFF, which was already final. Another reason to drop Prokka (D3 in the plan: Bakta; or pyrodigal for CDS coordinates only). | prokka.nf | [run] Rumen baseline |
| D2 | 🟠 | Resources: no process uses a label, so **every** task asks for 16 CPUs and 7 GB × attempt. metaSPAdes will OOM on real data, and SPAdes `-m` is not passed (default 250 GB). `COVERED_CDS` hard-codes `time 40.h` and bypasses `check_max`. | conf/base.config; spades/main.nf:9; covered_cds.nf:9 | [code] |

## E. Software environment / reproducibility

| ID | Sev | Problem | Where | Evidence |
|---|---|---|---|---|
| E1 | 🔴 | **TRANSDECODER is broken with any current TransDecoder.** The env is unpinned: 7.0.0 removed `TransDecoder.LongOrfs` ("command not found"). 5.7.1 nests outputs under `<outdir>/<input>.transdecoder_dir/`, so `mv ./longest_orfs.cds` fails. Only ≤ 5.5.0 works. | transdecoder.nf:26-27; environment.yml | [run] all three versions |
| E2 | 🔴 | Conda env creation is fragile: channels include `defaults` and `anaconda::yaml` (Anaconda ToS; conda ≥ 25 can refuse non-interactively); exact `python=3.9.4` forces ancient builds (pysam 0.21, samtools 1.18) and slow solves. **Issue #3**: env creation killed at the 20-min `conda.createTimeout` (status 143). Package-string `conda` directives (PROKKA/SPADES/FASTQC) depend on the user's global channel config. | environment.yml; module conda directives | [run] env resolved; bare spec failed with `channels: defaults` |
| E3 | 🟠 | kallisto is unpinned; the solve picked **0.50.1**, which dies with `Illegal instruction` on an AVX2 (non-AVX-512) Zen 3 CPU. | environment.yml | [run] exit 132 |
| E4 | 🟠 | **`--yaml` is broken (issue #6).** `parse_yaml.py` has its shebang on line 2, so it is not executable. PyYAML is not in the env (`anaconda::yaml` is libyaml). Paired libraries are emitted as L1 L2 … R1 R2, which mis-pairs kallisto input for >1 library. Single reads get mixed in. YAML-listed files are not staged, so it only works with absolute paths on a shared FS (no containers or cloud). `params.yaml` is undeclared and undocumented. | bin/parse_yaml.py; fastqc/kallisto/spades modules | [run] env lacks pyyaml; [code] |
| E5 | 🟠 | No working containers: `process.container = 'metaGT:dev'` doesn't exist, so `-profile docker/singularity` fails for every local module. The README claims Docker support. | nextflow.config:48 | [code] |
| E6 | 🟡 | Old pins: SPAdes 3.15.0 (2021; 4.x current), FastQC 0.11.9, Prokka 1.13. Unused deps in the env: markdown, pymdown-extensions, pygments. | | [run] |
| E7 | 🔴 | `bioconda::spades=3.15.0` now resolves with Python ≥ 3.10, and SPAdes < 3.15.4 crashes on it (`AttributeError: module 'collections' has no attribute 'Hashable'`). **Every read-based v1 run fails** at assembly. Baseline workaround: same SPAdes plus `python=3.9`. | spades/main.nf:14 | [run] Simple7 baseline 2026-11-28 |
| E8 | 🔴 | PROKKA's `bioconda::blast=2.9 bioconda::prokka` resolves to Prokka 1.13 + BLAST 2.9.0, which fails on Prokka's BLAST-v5 databases as soon as there are more than a handful of CDS (`BLAST Database error: Error pre-fetching sequence data`; the stderr is hidden by Prokka, so it only says `Could not run command`). **v1 cannot annotate any real-size assembly.** The toy test passed only because its 2 CDS never hit the failing path. Baseline workaround: Prokka 1.14.6 + BLAST 2.16. | prokka.nf:14 | [run] Simple7 + Medium20 baselines; reproduced with a single blastp |

## F. UX / docs / outputs

| ID | Sev | Problem | Evidence |
|---|---|---|---|
| F1 | 🟠 | README says `nextflow run metaGT …`. That works only from the clone's parent directory; anywhere else Nextflow tries `nextflow-io/metaGT` (**issue #4**). Should be `nextflow run ablab/metaGT -r <tag>` or a path. | issue #4 |
| F2 | 🟠 | No usage docs: parameter list, input formats, output description, read prep (**issue #2**). `--help` works but the schema is incomplete. | issues #2, #5, #6 |
| F3 | 🟡 | Schema/config drift: `yaml`, `threshold`, `prefix`, `singularity_pull_docker_container` undeclared; `"default": "null"` strings (noisy summary); schema `max_memory` 128.GB vs config 16.GB; `$id` points to nf-core/metaGT. | [code] |
| F4 | 🟡 | Version chaos: `VERSION`=0.1.0, manifest `1.0dev`, env name `metaGT-1.0`, empty CHANGELOG, no git tags/releases. | [code] |
| F5 | 🟡 | Misleading names: `unaligned.transcripts.fasta` (really "unused"), `*_cds_from_all_transcripts.fasta` (only the unused ones), `.csv` that is TSV, `abudance.tsv`, publish dir `covered/`. | [run] |
| F6 | 🟡 | Branding leftovers: nf-core ASCII logo, GraphAMR logo and config header, a MultiQC config with no MultiQC. `dag` is written as `.svg`, which needs Graphviz (warning in **issue #3**). | [run] |
| F7 | 🟡 | No QC/report: FastQC output is unused, and there is no MultiQC, assembly stats, or summary of how many CDS/ORFs/clusters came from where. | — |

## G. Dead code / hygiene (⚪)

* G1 `bin/extract_unaligned_transcripts.py`: dead since 95728b0 and broken (no `SeqIO` import, needs pandas).
  `bin/change_name.py` + the MINIMAP2 `transcripts` emit: output never consumed; prints every ID to stdout.
  Commented-out TransDecoder lines in minimap2.nf; commented conda directives in modules.
* G2 `.DS_Store` files committed; **no `.gitignore`**.
* G3 `conf/test_full.config` is the untouched nf-core template (exoseq/methylseq data). `summary` map
  `FIXME`. Three identical copies of `functions.nf`.
* G4 No CI, no nf-test, no pytest. The test profile has no reads, so SPAdes/FastQC/kallisto are never
  exercised, and the toy data (2 contigs, 4 transcripts) is too small to catch logic errors.

## H. Code vs. paper discrepancies (paper: PMC9651917, sections "Transcript correction", "Quality evaluation")

| ID | Sev | Discrepancy | Evidence |
|---|---|---|---|
| H1 | 🟠 | **Coverage threshold.** The paper says CDS with "at least 50% of their bases covered" are selected, "merely a default parameter [that] can be modified by the user". The code uses **> 0.25** (changed from 0.5 in 95728b0, Sep 2022), and the parameter cannot be set at all (C7). | git history; paper |
| H2 | 🟡 | **"Transcript correction" wording.** Maintainer's clarification (2026-11-27): the correction **is** the extraction of properly delimited metaG CDS for transcripts that cover a gene partially, in several fragments, or with excess (intergenic/operon) sequence. That is what the code does: fragments are "concatenated" and gaps "filled" implicitly by taking the genomic CDS. The paper's sentence about a consensus that "prioritizes assembled sequences in order to preserve any variants" was never implemented in any version: v0.1.0 copies Prokka `.ffn`; Dec 2021 and Sep 2022 extract from the genome. RNA-side variants are replaced by metaG sequence (see the T6 case below). | `git show v0.1.0/63156e1/main:bin/extract_covered_cds.py`; maintainer |
| H3 | 🟠 | **TransDecoder input.** Paper: "for all **unaligned** sequences MetaGT uses TransDecoder". Code since 95728b0: transcripts not overlapping any *covered* CDS (includes aligned ones), filtered by SPAdes header len/cov (C4). | paper; git |
| H4 | 🟡 | **Features described but absent.** Output FASTA "in which transcripts are marked as aligned or unaligned", and a command-line option to turn off unaligned-sequence processing. Neither exists. | paper; code |
| H5 | 🟡 | **Evaluation threshold.** Paper: a reference counts as captured at ≥ 95% covered by a single alignment. The analysis script on disk (`metaGT_analysis/*/count_stats.py`) uses 97.5% and does not check single-alignment explicitly. | paper; script |
| H6 | 🟠 | **Data availability.** The "SnailGut" accessions SRR8397925/SRR8416101 are a **beef-cattle rumen** study (PRJNA448333). Their read counts match Table 1 exactly. Mock16 runs are effectively single-end 75 bp, although the paper's pipeline only supports paired-end. | ENA/NCBI runinfo; see test-data.md |

Implication: the paper's numbers were likely produced with the Dec-2021 code (threshold 0.5, TransDecoder on
unaligned transcripts only), not current `main`. A baseline run of `main` might not reproduce Table 2 exactly.
H6 resolved: the maintainer confirms the SRA IDs are right, so the dataset is bovine rumen and the paper's "SnailGut" label is wrong.

### Correction check: synthetic cases (2026-11-27)

Repo scripts run unchanged: minimap2 `-aY --MD` → `extract_covered_cds.py` → `extract_unused.py`, threshold 0.25.
Harness: [`.claude/tools/correction_cases.py`](../tools/correction_cases.py). It is the seed for the v2 regression tests.

| Case (paper Fig. 2 type) | Setup | Result | Verdict |
|---|---|---|---|
| A: fragmented | gene1 (+, 1200 bp) covered by T1 + T2 (450 bp each, gap between) | cov 0.749, full genomic CDS extracted, seq correct | ✓ (off-by-one: should be 0.750, C3) |
| B: partial | gene2 (+) 33% by T3, plus 22% by operon transcript T4 | cov 0.554 (union), extracted, correct | ✓ |
| D: operon / intergenic | T4 spans gene2 tail + intergenic + 22% of gene3 (−) | gene3 not extracted (< 0.25). T4 is marked *used* via gene2, so gene3's segment **never reaches ORF calling either** | ✗ evidence lost (C2) |
| Over-extended | T5 = gene4 ± 100 bp | cov 0.999 (should be 1.0), exact CDS boundaries | ✓ (off-by-one) |
| Transcript reversed vs genome | T11 = revcomp of gene7 (− strand) | cov 0.998, extracted **antisense** | ✗ C13 |
| Divergent homolog | T6 = gene6 region at 88% identity (MAPQ 60, NM 128) | gene6 extracted as the **genomic** sequence (12% different from the RNA); no identity filter | ✗ / design (C3, H2) |
| Novel tail | T9 = 200 bp of gene6 end + 899 bp not in metaG (soft-clipped) | T9 *used* via gene6, so the 899 bp tail is **lost** | ✗ (C2) |
| Related strain, not expressed | gene8 = 95% copy of gene1 on another contig | not covered (minimap2 gave no secondary hit) | ✓ in this test; real strain mixtures still need a check |
| Unaligned | T7 (cov 10) | → TransDecoder | ✓ |
| Unaligned, low cov | T10 (cov 0.5) | dropped (len/cov filter) | by design |

Summary: the basic correction cases work: fragment union, partial, over-extended, operon splitting into single
CDS. The defects are strand orientation (C13), the off-by-one (C3), all-or-nothing "used" transcripts that drop
uncovered genes and novel sequence (C2), and the missing alignment-quality filter (C3).

---

## GitHub issues (ablab/metaGT)

| # | State | Topic | Root cause(s) here |
|---|---|---|---|
| 1 | closed | Request: hybrid (long-read) assembly | Feature; not implemented |
| 2 | closed | How to prepare input; bioconda install? | F2 (no usage docs); no release/packaging |
| 3 | **open** | Test profile fails: `minimap2: command not found`, then conda env creation timeouts; `checkHostname`; `single_end`/graphviz warnings | E2, A3, F6 (the `single_end` warning was fixed in 49a0404). The 2023 "fix conda" commit only helped NF 22.x |
| 4 | closed | `nextflow run metaGT` pulls `nextflow-io/metaGT` | F1 |
| 5 | closed | Aligning many MAGs (`--genome '*.fa'`) | **B1** (still present: only one MAG is effectively used); also F2 |
| 6 | **open** | `--yaml` undocumented; merged abundance table? | **E4**, B5, F2 |
| 7 | **open** | Test fails: `Cannot invoke method into() on null object` (main.nf:90) | **A1** (NF ≥ 25.10); after it, A2 on NF 26 |

---

## Test log (2026-11-27, host: Zen 3, conda 25.5.1 libmamba, channels=defaults)

1. NF 25.04.4, `-profile test,conda`: MINIMAP2 ✓, PROKKA ✓ (1.13), COVERED_CDS ✓ (tag "transcriptome"),
   TRANSDECODER ✗ (7.0.0: `TransDecoder.LongOrfs: command not found`), onComplete ✗ (`checkHostname`).
2. Resume with `withName:TRANSDECODER{conda='bioconda::transdecoder=5.7.1'}`: ✗ `mv: cannot stat './longest_orfs.cds'`.
3. Resume with transdecoder 5.5.0 + `--rna_reads` (2 synthetic samples): TRANSDECODER ✓, MMSEQS ✓
   (4 reps: 2 Prokka CDS + 2 TransDecoder ORFs from 1 transcript), KALLISTO_INDEX ✗ (0.50.1: Illegal instruction).
4. Resume with kallisto 0.51.1 (env file with conda-forge + bioconda): ✓ "Pipeline completed successfully",
   but **only 1 of 2 samples quantified**, 32.3% pseudoaligned.
5. NF 25.10.9 `-preview`: ✗ A1. NF 26.10.7 `-preview`: ✗ config parse (A2). `nextflow lint` (26.10.7): 55 errors / 16 files.

Artifacts (scratch, may be cleaned): `…/scratchpad/testrun/` (work dirs, logs `run*.log`, `fix_td.config`).
