#!/usr/bin/env python3
"""Score a metaGT v2 run on a paper dataset with metagt_eval.py (same protocol as tests/baseline_v1/evaluate_v1.py).

Usage: evaluate_v2.py <dataset> <run_dir> [--group <group>] [--sample <sample>] [--threads 16] [--work-dir <dir>]
  <run_dir> is the Nextflow launch directory (results/ and work/ inside); group defaults to the dataset name and
  sample to 'metaT' (the benchmark samplesheets use one metaT sample per dataset).
Simulated datasets: capture vs expressed truth (map-pb, 95% single alignment), genomic misassemblies (map-pb,
min gap 1000), frame, catalogue composition, salmon vs true read counts (all / detected).
Real datasets: completeness vs the group's predicted metagenome CDS, salmon vs minimap2 + featureCounts.
Writes <run_dir>/eval.json and prints a markdown row. Needs the eval env on PATH (pysam, scipy, minimap2, featureCounts).
"""
import argparse
import csv
import glob
import gzip
import json
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
EVAL = os.path.join(HERE, "metagt_eval.py")
SIM = "/abga/work/andreyp/data/meta"
CI = "/abga/work/andreyp/ci_metagt"
TRUTH = {
    "Simple7": ("metaT/simualtion/Base7_2", "metaG/simulation/base7/refs", "Base7_2"),
    "Medium20": ("metaT/simualtion/Base20_2", "metaG/simulation/base20/refs", "Base20_2"),
    "Complex32": ("metaT/simualtion/Complex35", "metaG/simulation/complex35/refs", "Complex35"),
}
REAL = {
    "HumanGut": CI + "/data/real/HumanGut/SRR5947907_{}.fastq.gz",
    "Rumen": CI + "/data/real/Rumen/SRR8416101_{}.fastq.gz",
}


def ev(*args):
    out = subprocess.run([sys.executable, EVAL, *args], check=True, capture_output=True, text=True).stdout
    return json.loads(out)


def gunzip_to(src, dst):
    with gzip.open(src, "rb") as fi, open(dst, "wb") as fo:
        shutil.copyfileobj(fi, fo)
    return dst


def task_dir(run_dir, work_dir, process):
    """Work directory of the latest run's <process> task (from the newest execution trace; COMPLETED or CACHED)."""
    traces = sorted(glob.glob(os.path.join(run_dir, "results", "pipeline_info", "execution_trace_*.txt")))
    with open(traces[-1]) as fh:
        hashes = [r["hash"] for r in csv.DictReader(fh, delimiter="\t")
                  if r["name"].split(" (")[0].endswith(":" + process) and r["status"] in ("COMPLETED", "CACHED")]
    if len(hashes) != 1:
        sys.exit("expected one %s task in %s, found %d" % (process, traces[-1], len(hashes)))
    found = glob.glob(os.path.join(work_dir, hashes[0] + "*"))
    if len(found) != 1:
        sys.exit("work directory for %s (%s) not found under %s" % (process, hashes[0], work_dir))
    return found[0]


def trace_stats(run_dir):
    unit = {"B": 1, "KB": 1e3, "MB": 1e6, "GB": 1e9, "TB": 1e12}
    peak, cpu_h, tasks = 0.0, 0.0, 0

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

    for f in glob.glob(os.path.join(run_dir, "results", "pipeline_info", "execution_trace_*.txt")):
        with open(f) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row.get("status") != "COMPLETED":
                    continue
                tasks += 1
                try:
                    n, u = row.get("peak_rss", "- -").split()
                    peak = max(peak, float(n) * unit[u])
                except (ValueError, KeyError):
                    pass
                try:
                    cpu_h += dur(row.get("realtime", "")) * float(row.get("%cpu", "0").rstrip("%")) / 100
                except ValueError:
                    pass
    return {"tasks_executed": tasks, "max_peak_rss_gb": round(peak / 1e9, 1), "cpu_hours": round(cpu_h, 2)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dataset", choices=sorted(TRUTH) + sorted(REAL))
    ap.add_argument("run_dir")
    ap.add_argument("--group")
    ap.add_argument("--sample", default="metaT")
    ap.add_argument("--threads", default="16")
    ap.add_argument("--work-dir", help="Nextflow work directory (default: <run_dir>/work)")
    a = ap.parse_args()
    group = a.group or a.dataset
    res_dir = os.path.join(a.run_dir, "results")
    cat_fna = os.path.join(res_dir, "catalogue", group, group + ".catalogue.fna")
    cat_tsv = os.path.join(res_dir, "catalogue", group, group + ".catalogue.tsv")
    quant = os.path.join(res_dir, "quantification", group, "%s_%s" % (group, a.sample), "quant.sf")
    tmp = tempfile.mkdtemp(prefix="eval_v2_")
    rna = gunzip_to(os.path.join(res_dir, "assembly", group, group + ".metatranscriptome.transcripts.fa.gz"),
                    os.path.join(tmp, "transcripts.fa"))
    res = {"dataset": a.dataset, "group": group}

    labels = {}
    with open(cat_tsv) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            labels[row["label"]] = labels.get(row["label"], 0) + 1
    res["catalogue"] = {"entries": sum(labels.values()), **labels}

    if a.dataset in REAL:
        # completeness vs the group's predicted metagenome CDS (pyrodigal genes)
        pyro = task_dir(a.run_dir, a.work_dir or os.path.join(a.run_dir, "work"), "PYRODIGAL")
        genes_fna = gunzip_to(os.path.join(pyro, "%s.metagenome.fna.gz" % group), os.path.join(tmp, "genes.fna"))
        truth = genes_fna
    else:
        metat, refs, _ = TRUTH[a.dataset]
        truth = os.path.join(SIM, metat, "expressed_transcripts.fasta")
        genomes = sorted(glob.glob(os.path.join(SIM, refs, "*.fna")))
    for tool, fa in (("rnaSPAdes", rna), ("MetaGT_v2", cat_fna)):
        r = {"capture": ev("capture", "--truth", truth, "--assembly", fa, "--preset", "map-pb", "--threads", a.threads)}
        if a.dataset not in REAL:
            r["misassembly"] = ev("misassembly", "--genomes", *genomes, "--assembly", fa, "--preset", "map-pb",
                                  "--min-gap", "1000", "--threads", a.threads)
        res[tool] = r
    res["MetaGT_v2"]["frame"] = ev("frame", "--fasta", cat_fna)

    if a.dataset in REAL:
        # compare like with like: featureCounts strandedness from the library type salmon used
        with open(os.path.join(res_dir, "quantification", group, group + ".quant_summary.tsv")) as fh:
            libtype = {r["sample"]: r["library_type"] for r in csv.DictReader(fh, delimiter="\t")}.get(a.sample, "")
        fc_strand = {"ISR": "2", "SR": "2", "ISF": "1", "SF": "1"}.get(libtype, "0")
        res["library_type"] = libtype
        contigs = glob.glob(os.path.join(res_dir, "assembly", group, group + ".metagenome.scaffolds.fa.gz"))[0]
        gff = glob.glob(os.path.join(res_dir, "genes", group, group + ".metagenome.gff.gz"))[0]
        res["MetaGT_v2"]["quant_vs_featurecounts"] = ev(
            "realquant", "--genome", gunzip_to(contigs, os.path.join(tmp, "contigs.fa")),
            "--gff", gunzip_to(gff, os.path.join(tmp, "genes.gff")),
            "--reads1", REAL[a.dataset].format(1), "--reads2", REAL[a.dataset].format(2),
            "--abundance", quant, "--fc-strand", fc_strand, "--threads", a.threads)
    else:
        metat, _, tname = TRUTH[a.dataset]
        res["MetaGT_v2"]["quant"] = ev("quant", "--abundance", quant, "--assembly", cat_fna, "--truth",
                                       os.path.join(SIM, metat, "rsem_data", "RSEM.reference.transcripts.fa"),
                                       "--truth-counts", os.path.join(CI, "truth", tname + ".counts.tsv"),
                                       "--threads", a.threads)
    res["performance"] = trace_stats(a.run_dir)
    shutil.rmtree(tmp, ignore_errors=True)
    with open(os.path.join(a.run_dir, "eval.json"), "w") as f:
        json.dump(res, f, indent=2)

    v2 = res["MetaGT_v2"]
    q = v2.get("quant") or {}
    print("| %s | rnaSPAdes | %d | %d | %.1f | %s | | | |" % (
        a.dataset, res["rnaSPAdes"]["capture"]["sequences"], res["rnaSPAdes"]["capture"]["unaligned"],
        res["rnaSPAdes"]["capture"]["captured_95_pct"], res["rnaSPAdes"].get("misassembly", {}).get("misassembled", "–")))
    print("| %s | MetaGT v2 | %d | %d | %.1f | %s | %s%% | %s | %s |" % (
        a.dataset, v2["capture"]["sequences"], v2["capture"]["unaligned"], v2["capture"]["captured_95_pct"],
        v2.get("misassembly", {}).get("misassembled", "–"), v2["frame"]["reverse_only_pct"],
        "%s / %s" % (q.get("spearman"), q.get("spearman_detected")) if q else
        v2["quant_vs_featurecounts"].get("spearman_vs_featurecounts"),
        " / ".join("%s %d" % kv for kv in sorted(labels.items()))))
    return 0


if __name__ == "__main__":
    sys.exit(main())
