#!/bin/bash
# Run metaGT v1.0.0 (tag) as the Phase-0 baseline on one dataset, at one or more CDS coverage thresholds.
# Usage: run_v1_baseline.sh <dataset from datasets.tsv> [thresholds, default: "0.25 0.5"]
# Optional environment:
#   V1_PERF=1           use covered_cds_perf.patch (output-identical, bugs.md P1/P3) and 16 COVERED_CDS workers.
#                       Needed for Rumen, where plain v1's COVERED_CDS would take an estimated 1-2 weeks.
#   V1_GENOME=<fa>      give v1 a pre-built metagenome assembly (--genome) instead of --dna_reads, e.g. metaSPAdes
#                       scaffolds with IDs shortened for Prokka (C1, see c1_short_ids.py).
#   V1_TRANSCRIPTOME=<fa> same for the metatranscriptome assembly (--transcriptome). --rna_reads is still passed
#                       for kallisto.
#   V1_GFF=<gff>        a ready Prokka GFF for that genome (--gff), skipping PROKKA. Rumen: Prokka 1.14.6's tbl2asn
#                       step (GenBank/Sequin output that metaGT never reads) ran for hours; the GFF was already final.
# The 0.25 run is plain v1. Later thresholds reuse its assemblies/alignments via -resume.
# Patch applied to the v1 copy: the already-computed (but unused) `treshhold` variable in modules/local/covered_cds.nf is
# appended to the extract_covered_cds.py call. It is empty unless --threshold is given, so the 0.25 run equals pristine v1.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(git -C "$HERE" rev-parse --show-toplevel)
BASE=${METAGT_CI:-/abga/work/andreyp/ci_metagt}/baseline_v1
DS=$1; shift
THRS=${*:-0.25 0.5}
CODE=$BASE/code/v1.0.0_threshold-wired; CFG=$HERE/v1_overrides.config
[ "${V1_PERF:-0}" = 1 ] && { CODE=${CODE}_perf; CFG=$CFG,$HERE/v1_perf.config; }
if [ ! -f "$CODE/main.nf" ]; then
  mkdir -p "$CODE"
  git -C "$REPO" archive v1.0.0 | tar -x -C "$CODE"
  sed -i 's|\(--output \${prefix}_covered_cds\)[[:space:]]*$|\1 $treshhold|' "$CODE/modules/local/covered_cds.nf"
  grep -q 'covered_cds \$treshhold' "$CODE/modules/local/covered_cds.nf" || { echo "patch failed" >&2; exit 1; }
  if [ "${V1_PERF:-0}" = 1 ]; then patch -p1 -d "$CODE" < "$HERE/covered_cds_perf.patch" || { echo "perf patch failed" >&2; exit 1; }; fi
fi
read -r DNA RNA < <(awk -F'\t' -v d="$DS" '$1==d{print $2, $3}' "$HERE/datasets.tsv")
[ -n "${DNA:-}" ] || { echo "unknown dataset $DS" >&2; exit 1; }
INPUTS=(--dna_reads "$DNA" --rna_reads "$RNA")
[ -n "${V1_GENOME:-}" ] && INPUTS=(--genome "$V1_GENOME" --rna_reads "$RNA")
[ -n "${V1_TRANSCRIPTOME:-}" ] && INPUTS+=(--transcriptome "$V1_TRANSCRIPTOME")
[ -n "${V1_GFF:-}" ] && INPUTS+=(--gff "$V1_GFF")
VARIANT="${V1_PERF:+ perf}${V1_GENOME:+ genome=$V1_GENOME}${V1_TRANSCRIPTOME:+ transcriptome=$V1_TRANSCRIPTOME}${V1_GFF:+ gff=$V1_GFF}"
RUN=$BASE/runs/$DS; mkdir -p "$RUN"; cd "$RUN"
export BASELINE_DIR=$HERE NXF_VER=25.04.4
resume="-resume"   # always: a rerun after a failure reuses finished tasks (e.g. SPAdes)
for t in $THRS; do
  tp=""; [ "$t" = "0.25" ] || tp="--threshold $t"
  echo "[$(date -Is)] $DS threshold=$t$VARIANT" | tee -a "$RUN/runs.log"
  nextflow run "$CODE" -profile conda -c "$CFG" \
    "${INPUTS[@]}" $tp \
    --outdir "$RUN/out_t$t" -w "$BASE/work/$DS" -ansi-log false $resume > "$RUN/nextflow_t$t.log" 2>&1 \
    && echo "[$(date -Is)] $DS threshold=$t OK" | tee -a "$RUN/runs.log" \
    || { echo "[$(date -Is)] $DS threshold=$t FAILED (see $RUN/nextflow_t$t.log)" | tee -a "$RUN/runs.log"; exit 1; }
done
