#!/usr/bin/env python3
"""Score a metaGT v1 baseline run (tests/baseline_v1/run_v1_baseline.sh) with tests/github/metagt_eval.py.

Usage: evaluate_v1.py <dataset> <threshold> [--base /abga/work/andreyp/ci_metagt]
Writes <run>/eval_t<threshold>.json and prints a markdown table.
Simulated datasets: capture vs expressed truth, genomic misassemblies, kallisto vs true counts.
Real datasets (paper protocol): completeness vs CDS predicted on the metaG assembly, kallisto vs minimap2+featureCounts.
Requires the eval env on PATH (python with pysam/scipy/biopython, minimap2).
"""
import argparse
import csv
import glob
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
EVAL = os.path.join(HERE, "..", "github", "metagt_eval.py")
SIM = "/abga/work/andreyp/data/meta"
TRUTH = {
    "Simple7": ("metaT/simualtion/Base7_2", "metaG/simulation/base7/refs", "Base7_2"),
    "Medium20": ("metaT/simualtion/Base20_2", "metaG/simulation/base20/refs", "Base20_2"),
    "Complex32": ("metaT/simualtion/Complex35", "metaG/simulation/complex35/refs", "Complex35"),
}
REAL = {
    "HumanGut": "/abga/work/andreyp/ci_metagt/data/real/HumanGut/SRR5947907_{}.fastq.gz",
    "Rumen": "/abga/work/andreyp/ci_metagt/data/real/Rumen/SRR8416101_{}.fastq.gz",
}


def ev(*args):
    out = subprocess.run([sys.executable, EVAL, *args], check=True, capture_output=True, text=True).stdout
    return json.loads(out)


def trace_stats(run_dir, threshold):
    files = sorted(glob.glob(os.path.join(run_dir, "out_t%s" % threshold, "pipeline_info", "execution_trace_*.txt")))
    if not files:
        return {}
    peak, cpu_h, tasks = 0, 0.0, 0
    unit = {"B": 1, "KB": 1e3, "MB": 1e6, "GB": 1e9, "TB": 1e12}

    def mem(v):
        try:
            n, u = v.split()
            return float(n) * unit[u]
        except Exception:
            return 0.0

    def dur(v):
        tot = 0.0
        for tok in v.split():
            for suf, mult in (("ms", 1 / 3600000), ("s", 1 / 3600), ("m", 1 / 60), ("h", 1), ("d", 24)):
                if tok.endswith(suf):
                    try:
                        tot += float(tok[: -len(suf)]) * mult
                    except ValueError:
                        pass
                    break
        return tot

    for f in files:  # resumed runs: count only tasks executed in this run (status COMPLETED, not CACHED)
        with open(f) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row.get("status") != "COMPLETED":
                    continue
                tasks += 1
                peak = max(peak, mem(row.get("peak_rss", "-")))
                try:
                    cpu_h += dur(row.get("realtime", "")) * float(row.get("%cpu", "0").rstrip("%")) / 100
                except ValueError:
                    pass
    return {"tasks_executed": tasks, "max_peak_rss_gb": round(peak / 1e9, 1), "cpu_hours": round(cpu_h, 2)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dataset", choices=sorted(TRUTH) + sorted(REAL))
    ap.add_argument("threshold")
    ap.add_argument("--base", default="/abga/work/andreyp/ci_metagt")
    ap.add_argument("--threads", default="16")
    a = ap.parse_args()
    real = a.dataset in REAL
    run = os.path.join(a.base, "baseline_v1", "runs", a.dataset)
    out = os.path.join(run, "out_t%s" % a.threshold)
    rep = glob.glob(os.path.join(out, "rep_seq", "*.rep_seq.fasta"))[0]
    rna = (glob.glob(os.path.join(out, "spades", "*.transcripts.fa")) +   # or given with V1_TRANSCRIPTOME
           glob.glob(os.path.join(run, "input", "*.transcriptome.fa")))[0]
    # Prokka outputs: from the run, or given with V1_GFF (run_dir/input/*.prokka.{gff,ffn}, Prokka skipped)
    prokka = lambda ext: (glob.glob(os.path.join(out, "prokka", "*." + ext)) +
                          glob.glob(os.path.join(run, "input", "*.prokka." + ext)))[0]
    if real:
        truth = prokka("ffn")   # completeness vs CDS predicted on the metaG assembly
    else:
        metat, refs, tname = TRUTH[a.dataset]
        truth = os.path.join(SIM, metat, "expressed_transcripts.fasta")
        genomes = sorted(glob.glob(os.path.join(SIM, refs, "*.fna")))
        counts = os.path.join(a.base, "truth", tname + ".counts.tsv")
    res = {"dataset": a.dataset, "threshold": a.threshold, "truth": "metaG CDS (Prokka)" if real else "expressed transcripts"}
    for tool, fa in (("rnaSPAdes", rna), ("MetaGT_v1", rep)):
        r = {"capture": ev("capture", "--truth", truth, "--assembly", fa, "--threads", a.threads)}
        if not real:
            r["misassembly"] = ev("misassembly", "--genomes", *genomes, "--assembly", fa, "--preset", "map-pb",
                                  "--threads", a.threads)
        if tool == "MetaGT_v1":
            r["frame"] = ev("frame", "--fasta", fa)
            ids = [l[1:].split()[0] for l in open(fa) if l.startswith(">")]
            r["catalogue"] = {"entries": len(ids), "transdecoder_orfs": sum(".p" in i for i in ids)}
            r["catalogue"]["metag_cds"] = r["catalogue"]["entries"] - r["catalogue"]["transdecoder_orfs"]
            ab = glob.glob(os.path.join(out, "kallisto", "abudance.tsv"))
            if ab and real:
                # the genome v1 actually annotated: a pre-built one given with V1_GENOME (run_dir/input) wins
                genome = (glob.glob(os.path.join(run, "input", "*.genome.fa")) +
                          glob.glob(os.path.join(out, "spades", "*.scaffolds.fa")))[0]
                r["quant_kallisto_vs_featurecounts"] = ev(
                    "realquant", "--genome", genome,
                    "--gff", prokka("gff"),
                    "--reads1", REAL[a.dataset].format(1), "--reads2", REAL[a.dataset].format(2),
                    "--abundance", ab[0], "--threads", a.threads)
            elif ab:
                r["quant_kallisto"] = ev("quant", "--abundance", ab[0], "--assembly", fa, "--truth",
                                         os.path.join(SIM, metat, "rsem_data", "RSEM.reference.transcripts.fa"),
                                         "--truth-counts", counts, "--threads", a.threads)
        res[tool] = r
    res["performance"] = trace_stats(run, a.threshold)
    with open(os.path.join(run, "eval_t%s.json" % a.threshold), "w") as f:
        json.dump(res, f, indent=2)
    print("| dataset | t | tool | #seqs | #unaligned | captured 95%% (%s) | misasm (map-pb) | reverse-only %% | kallisto Spearman (all / detected) |"
          % ("metaG CDS" if real else "truth"))
    print("|---|---|---|---|---|---|---|---|---|")
    for tool in ("rnaSPAdes", "MetaGT_v1"):
        r = res[tool]
        c = r["capture"]
        qs = r.get("quant_kallisto")
        q = ("%s / %s" % (qs["spearman"], qs.get("spearman_detected"))) if qs else \
            r.get("quant_kallisto_vs_featurecounts", {}).get("spearman_vs_featurecounts")
        print("| %s | %s | %s | %d | %d | %.1f | %s | %s | %s |" % (
            a.dataset, a.threshold, tool, c["sequences"], c["unaligned"], c["captured_95_pct"],
            r.get("misassembly", {}).get("misassembled", "–"), r.get("frame", {}).get("reverse_only_pct", "–"),
            q if q is not None else "–"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
