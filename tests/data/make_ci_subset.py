#!/usr/bin/env python3
"""Cut the tiny CI dataset for metaGT from the Simple7 simulation (lab copy = Zenodo 10.5281/zenodo.7152149).

Takes a window of one replicon and produces:
  genome_window.fasta                   the window sequence (reference for truth/eval only)
  genes.gff3                            RefSeq gene/CDS features inside the window, coordinates shifted to the window
  metaG_R1.fastq.gz, metaG_R2.fastq.gz  read pairs simulated from the replicon whose mates both map inside the window
                                        and outside the --metag-holes, downsampled to --metag-cov. The holes make the
                                        assembly fragmented on purpose: genes inside a hole are metaG-absent (ORF
                                        calling), genes cut by a hole edge are partial CDS at contig ends (edge rule,
                                        short partial CDS filter).
  metaT_S{1,2}_R{1,2}.fastq.gz          two disjoint metaT "samples": pairs simulated from transcripts (genes) lying
                                        fully inside the window, each downsampled to --metat-pairs. S2 keeps a pair
                                        with probability w_t / skew, w_t log-uniform in [1/skew, skew] per transcript,
                                        so S1 and S2 differ per gene (a sample swap or double counting is detectable).
  truth_transcripts.fasta               transcripts in the window with simulator TPM >= 1 (the capture truth set)
  truth_counts.tsv                      per-transcript read-pair counts in S1 and S2, rebuilt from RSEM read names,
                                        and the S2 weight
  provenance.json                       inputs, parameters and file checksums
Single-end tests use the R1 files only.

Read naming relied on: metaG (InSilicoSeq) `@<replicon>_<n>_<m>[/1]`; metaT (RSEM) `@<rid>_<dir>_<sid>_<pos>_<ins>/1`,
where sid is the 1-based index into rsem_data/RSEM.reference.transcripts.fa (0 = noise read).
Requires: minimap2 on PATH, pysam.
"""
import argparse
import gzip
import hashlib
import json
import os
import random
import subprocess
import sys
import tempfile
from collections import Counter

import pysam

SIM = "/abga/work/andreyp/data/meta"


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def fastq_records(path):
    with open_text(path) as f:
        while True:
            h = f.readline()
            if not h:
                return
            s, p, q = f.readline(), f.readline(), f.readline()
            yield h, s, p, q


def read_base(name_line):
    return name_line[1:].split()[0].rsplit("/", 1)[0]


def gff_window(gff_paths, replicon, start, end):
    """Features fully inside [start, end) (0-based half-open window) on `replicon`, shifted to window coordinates."""
    out, gene_ids = [], set()
    for path in gff_paths:
        for line in open(path):
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[0] != replicon or f[2] in ("region",):
                continue
            s, e = int(f[3]), int(f[4])
            if s - 1 < start or e > end:
                continue
            f[0] = "window"
            f[3], f[4] = str(s - start), str(e - start)
            out.append("\t".join(f))
            if f[2] == "gene":
                for kv in f[8].split(";"):
                    if kv.startswith("ID="):
                        gene_ids.add(kv[3:])
    return out, gene_ids


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--metag-dir", default=f"{SIM}/metaG/simulation/base7")
    ap.add_argument("--metat-dir", default=f"{SIM}/metaT/simualtion/Base7_2")
    ap.add_argument("--replicon", default="NC_021085.1", help="default: Cutibacterium acnes HL096PA1 chromosome")
    ap.add_argument("--start", type=int, default=0)
    ap.add_argument("--end", type=int, default=200_000)
    ap.add_argument("--metag-cov", type=float, default=20.0)
    ap.add_argument("--metag-holes", default="12248-14248,120000-135000,172543-174000",
                    help="comma-separated window intervals (0-based, half-open) without metaG reads; '' = none")
    ap.add_argument("--metat-pairs", type=int, default=12_000, help="read pairs per metaT sample")
    ap.add_argument("--s2-skew", type=float, default=4.0, help="max per-transcript fold change of S2 vs S1 (1 = none)")
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("-o", "--outdir", required=True)
    a = ap.parse_args()
    rnd = random.Random(a.seed)
    holes = [tuple(int(x) for x in h.split("-")) for h in a.metag_holes.split(",") if h]
    os.makedirs(a.outdir, exist_ok=True)
    out = lambda n: os.path.join(a.outdir, n)
    refs = os.path.join(a.metag_dir, "refs")

    # 1. window sequence + features
    window = None
    for fn in sorted(os.listdir(refs)):
        if fn.endswith(".fna"):
            with pysam.FastxFile(os.path.join(refs, fn)) as fh:
                for rec in fh:
                    if rec.name == a.replicon:
                        window = rec.sequence[a.start:a.end]
    if window is None:
        sys.exit("replicon %s not found in %s" % (a.replicon, refs))
    with open(out("genome_window.fasta"), "w") as f:
        f.write(">window %s:%d-%d\n%s\n" % (a.replicon, a.start + 1, a.end, window))
    gffs = [os.path.join(refs, fn) for fn in sorted(os.listdir(refs)) if fn.endswith(".gff")]
    feats, gene_ids = gff_window(gffs, a.replicon, a.start, a.end)
    with open(out("genes.gff3"), "w") as f:
        f.write("##gff-version 3\n##sequence-region window 1 %d\n" % len(window))
        f.write("\n".join(feats) + "\n")
    print("window %s:%d-%d, %d features, %d genes" % (a.replicon, a.start, a.end, len(feats), len(gene_ids)), file=sys.stderr)

    # 2. metaG: pairs from the replicon whose mates both map inside the window
    r1p, r2p = (os.path.join(a.metag_dir, "Illumina_R%d.fastq" % i) for i in (1, 2))
    with tempfile.TemporaryDirectory() as tmp:
        c1, c2 = os.path.join(tmp, "c1.fq"), os.path.join(tmp, "c2.fq")
        n_cand = 0
        # The lab copy names mates inconsistently (R1 `@X_0_0_1`, R2 `@X_0_0/2`): take the base from R2 and
        # write normalized `<base>/1` / `<base>/2` headers so tools that pair by name work.
        with open(c1, "w") as o1, open(c2, "w") as o2:
            for x, y in zip(fastq_records(r1p), fastq_records(r2p)):
                base = read_base(y[0])
                if base.startswith(a.replicon + "_"):
                    o1.write("@%s/1\n%s%s%s" % (base, x[1], x[2], x[3]))
                    o2.write("@%s/2\n%s%s%s" % (base, y[1], y[2], y[3]))
                    n_cand += 1
        sam = os.path.join(tmp, "m.sam")
        with open(sam, "w") as fo:
            subprocess.run(["minimap2", "-ax", "sr", "-t", str(a.threads), out("genome_window.fasta"), c1, c2],
                           stdout=fo, stderr=subprocess.DEVNULL, check=True)
        mapped, in_hole = Counter(), set()
        with pysam.AlignmentFile(sam, "r") as s:
            for r in s:
                if not r.is_unmapped and not r.is_secondary and not r.is_supplementary:
                    mapped[r.query_name] += 1
                    if any(r.reference_start < he and r.reference_end > hs for hs, he in holes):
                        in_hole.add(r.query_name)
        inside = [q for q, n in mapped.items() if n == 2 and q not in in_hole]
        read_len = 126  # Simple7 metaG mean read length
        want = int(a.metag_cov * len(window) / (2 * read_len))
        keep = set(rnd.sample(sorted(inside), min(want, len(inside))))
        n_g = 0
        with gzip.open(out("metaG_R1.fastq.gz"), "wt") as o1, gzip.open(out("metaG_R2.fastq.gz"), "wt") as o2:
            for x, y in zip(fastq_records(c1), fastq_records(c2)):
                if read_base(x[0]) in keep:
                    o1.write("".join(x)); o2.write("".join(y)); n_g += 1
    print("metaG: %d replicon pairs, %d inside window outside holes %s, kept %d (~%.0fx)" % (
        n_cand, len(inside), holes, n_g, n_g * 2 * read_len / len(window)), file=sys.stderr)

    # 3. metaT: pairs from transcripts inside the window, split into two disjoint samples (S2 skewed per transcript)
    rs = os.path.join(a.metat_dir, "rsem_data")
    order, tseq, cur = [], {}, None
    for line in open(os.path.join(rs, "RSEM.reference.transcripts.fa")):
        line = line.strip()
        if line.startswith(">"):
            cur = line[1:].split()[0]; order.append(cur); tseq[cur] = []
        else:
            tseq[cur].append(line)
    tpm = {}
    for line in open(os.path.join(rs, "RSEM.counts.tsv")):
        v = line.split("\t")
        if v[0] != "transcript_id":
            tpm[v[0]] = float(v[5])
    win_tx = {i + 1: t for i, t in enumerate(order) if t in gene_ids}
    pairs = []
    t1p, t2p = (os.path.join(a.metat_dir, "Illumina.simulated_%d.fq.gz" % i) for i in (1, 2))
    for x, y in zip(fastq_records(t1p), fastq_records(t2p)):
        sid = int(read_base(x[0]).split("_")[2])
        if sid in win_tx:
            pairs.append(("".join(x), "".join(y), win_tx[sid]))
    rnd.shuffle(pairs)
    half = len(pairs) // 2
    weight = {t: a.s2_skew ** rnd.uniform(-1, 1) for t in sorted(win_tx.values())}
    s2 = [p for p in pairs[half:] if rnd.random() < weight[p[2]] / a.s2_skew]
    counts = {"S1": Counter(), "S2": Counter()}
    for name, chunk in (("S1", pairs[:half][: a.metat_pairs]), ("S2", s2[: a.metat_pairs])):
        with gzip.open(out("metaT_%s_R1.fastq.gz" % name), "wt") as o1, gzip.open(out("metaT_%s_R2.fastq.gz" % name), "wt") as o2:
            for x, y, t in chunk:
                o1.write(x); o2.write(y); counts[name][t] += 1
    with open(out("truth_counts.tsv"), "w") as f:
        f.write("transcript_id\tlength\ttpm_input\tS1\tS2\ts2_weight\n")
        for t in sorted(win_tx.values()):
            f.write("%s\t%d\t%.3f\t%d\t%d\t%.3f\n" % (t, len("".join(tseq[t])), tpm.get(t, 0.0), counts["S1"][t],
                                                     counts["S2"][t], weight[t]))
    expressed = [t for t in sorted(win_tx.values()) if tpm.get(t, 0.0) >= 1.0]
    with open(out("truth_transcripts.fasta"), "w") as f:
        for t in expressed:
            f.write(">%s\n%s\n" % (t, "".join(tseq[t])))
    print("metaT: %d transcripts in window (%d expressed), %d pairs available, S1=%d S2=%d" % (
        len(win_tx), len(expressed), len(pairs), sum(counts["S1"].values()), sum(counts["S2"].values())), file=sys.stderr)

    prov = {"script": "tests/data/make_ci_subset.py", "args": vars(a),
            "source": "metaGT paper simulation Simple7 (Zenodo 10.5281/zenodo.7152149)",
            "files": {fn: {"bytes": os.path.getsize(out(fn)), "md5": md5(out(fn))}
                      for fn in sorted(os.listdir(a.outdir)) if fn != "provenance.json"}}
    with open(out("provenance.json"), "w") as f:
        json.dump(prov, f, indent=2)
    return 0


if __name__ == "__main__":
    sys.exit(main())
