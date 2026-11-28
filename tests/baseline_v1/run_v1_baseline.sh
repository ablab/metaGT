#!/bin/bash
# Run metaGT v1.0.0 (tag) as the Phase-0 baseline on one dataset, at one or more CDS coverage thresholds.
# Usage: run_v1_baseline.sh <dataset from datasets.tsv> [thresholds, default: "0.25 0.5"]
# The 0.25 run is plain v1. Later thresholds reuse its assemblies/alignments via -resume.
# Patch applied to the v1 copy: the already-computed (but unused) `treshhold` variable in modules/local/covered_cds.nf is
# appended to the extract_covered_cds.py call. It is empty unless --threshold is given, so the 0.25 run equals pristine v1.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(git -C "$HERE" rev-parse --show-toplevel)
BASE=${METAGT_CI:-/abga/work/andreyp/ci_metagt}/baseline_v1
DS=$1; shift
THRS=${*:-0.25 0.5}
CODE=$BASE/code/v1.0.0_threshold-wired
if [ ! -f "$CODE/main.nf" ]; then
  mkdir -p "$CODE"
  git -C "$REPO" archive v1.0.0 | tar -x -C "$CODE"
  sed -i 's|\(--output \${prefix}_covered_cds\)[[:space:]]*$|\1 $treshhold|' "$CODE/modules/local/covered_cds.nf"
  grep -q 'covered_cds \$treshhold' "$CODE/modules/local/covered_cds.nf" || { echo "patch failed" >&2; exit 1; }
fi
read -r DNA RNA < <(awk -F'\t' -v d="$DS" '$1==d{print $2, $3}' "$HERE/datasets.tsv")
[ -n "${DNA:-}" ] || { echo "unknown dataset $DS" >&2; exit 1; }
RUN=$BASE/runs/$DS; mkdir -p "$RUN"; cd "$RUN"
export BASELINE_DIR=$HERE NXF_VER=25.04.4
resume="-resume"   # always: a rerun after a failure reuses finished tasks (e.g. SPAdes)
for t in $THRS; do
  tp=""; [ "$t" = "0.25" ] || tp="--threshold $t"
  echo "[$(date -Is)] $DS threshold=$t" | tee -a "$RUN/runs.log"
  nextflow run "$CODE" -profile conda -c "$HERE/v1_overrides.config" \
    --dna_reads "$DNA" --rna_reads "$RNA" $tp \
    --outdir "$RUN/out_t$t" -w "$BASE/work/$DS" -ansi-log false $resume > "$RUN/nextflow_t$t.log" 2>&1 \
    && echo "[$(date -Is)] $DS threshold=$t OK" | tee -a "$RUN/runs.log" \
    || { echo "[$(date -Is)] $DS threshold=$t FAILED (see $RUN/nextflow_t$t.log)" | tee -a "$RUN/runs.log"; exit 1; }
done
