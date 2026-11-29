#!/usr/bin/env python3
"""metaGT benchmark assessments, following the protocol of the metaGT paper
(Shafranskaya et al., Front. Microbiol. 2022, "Quality evaluation").

Subcommands
  capture      Map assembled sequences to the true (expressed) transcripts with `minimap2 -ax map-pb`
               (the paper's command) and report: # sequences, # unaligned, % captured transcripts. A truth
               transcript is captured if >= --min-cov (default 0.95) of its length is covered by a single
               alignment. Also reports the 0.975 variant used by the old count_stats.py, and the "no extra"
               variant (the query is also >= the threshold aligned).
  misassembly  Map assembled sequences to reference genomes. A sequence is misassembled if its alignment parts
               (primary + supplementary) hit different genomes, or the same genome >= --min-gap bp apart
               (including different replicons of that genome).
  sam2fasta    Recover query sequences (primary/unmapped records) from a minimap2 SAM. Used to rebuild the
               paper-era assemblies from the saved analysis SAMs.

Each assessment prints a JSON dict of metrics (or writes it with --out).
Requires: minimap2 on PATH (unless --sam is given), pysam.
"""
import argparse
import json
import os
import subprocess
import sys
import tempfile
from collections import defaultdict

import pysam


def run_minimap2(ref, query, out_sam, threads, preset, extra=()):
    cmd = ["minimap2", "-a", "-x", preset, "-t", str(threads), *extra, ref, query]
    with open(out_sam, "w") as out:
        subprocess.run(cmd, stdout=out, stderr=subprocess.DEVNULL, check=True)


def full_query_length(aln):
    """Query length including clipped bases (secondary records in minimap2 SAM carry no SEQ)."""
    return aln.infer_read_length() or aln.query_length


def assess_capture(sam_path, thresholds=(0.95, 0.975)):
    sam = pysam.AlignmentFile(sam_path, "r")
    ref_len = dict(zip(sam.references, sam.lengths))
    queries, mapped = set(), set()
    best_ref = defaultdict(float)                       # truth -> best single-alignment ref fraction
    no_extra = {t: set() for t in thresholds}           # truth captured with query also >= t aligned
    for a in sam:
        queries.add(a.query_name)
        if a.is_unmapped:
            continue
        mapped.add(a.query_name)
        rlen = ref_len[a.reference_name]
        rfrac = a.reference_length / rlen
        if rfrac > best_ref[a.reference_name]:
            best_ref[a.reference_name] = rfrac
        qlen = full_query_length(a)
        qfrac = a.query_alignment_length / qlen if qlen else 0.0
        for t in thresholds:
            if rfrac >= t and qfrac >= t:
                no_extra[t].add(a.reference_name)
    n_truth = len(ref_len)
    res = {
        "sequences": len(queries),
        "unaligned": len(queries - mapped),
        "truth_transcripts": n_truth,
    }
    for t in thresholds:
        tag = ("%g" % (t * 100)).replace(".", "_")
        cap = sum(1 for v in best_ref.values() if v >= t)
        res["captured_%s" % tag] = cap
        res["captured_%s_pct" % tag] = round(100.0 * cap / n_truth, 2) if n_truth else 0.0
        res["captured_no_extra_%s_pct" % tag] = round(100.0 * len(no_extra[t]) / n_truth, 2) if n_truth else 0.0
    return res


def load_contig2genome(genome_files):
    c2g = {}
    for path in genome_files:
        name = os.path.basename(path)
        for suf in (".gz", ".fna", ".fasta", ".fa"):
            name = name[: -len(suf)] if name.endswith(suf) else name
        with pysam.FastxFile(path) as fh:
            for rec in fh:
                c2g[rec.name] = name
    return c2g


def assess_misassembly(sam_path, contig2genome, min_gap=1000):
    sam = pysam.AlignmentFile(sam_path, "r")
    parts = defaultdict(list)
    queries = set()
    for a in sam:
        queries.add(a.query_name)
        if a.is_unmapped or a.is_secondary:
            continue
        parts[a.query_name].append((a.reference_name, a.reference_start, a.reference_end))
    mis_genomes, mis_distant = 0, 0
    for q, ps in parts.items():
        if len(ps) < 2:
            continue
        genomes = {contig2genome.get(r, r) for r, _, _ in ps}
        if len(genomes) > 1:
            mis_genomes += 1
            continue
        ps.sort(key=lambda p: (p[0], p[1]))
        distant = False
        for (r1, s1, e1), (r2, s2, e2) in zip(ps, ps[1:]):
            if r1 != r2 or s2 - e1 >= min_gap or e1 - s2 >= min_gap:
                distant = True
                break
        mis_distant += distant
    return {
        "sequences": len(queries),
        "aligned": len(parts),
        "misassembled": mis_genomes + mis_distant,
        "misassembled_different_genomes": mis_genomes,
        "misassembled_same_genome_distant": mis_distant,
    }


def sam2fasta(sam_path, out_fasta):
    seen = set()
    n = 0
    with pysam.AlignmentFile(sam_path, "r") as sam, open(out_fasta, "w") as out:
        for a in sam:
            if a.is_secondary or a.is_supplementary or a.query_name in seen or not a.query_sequence:
                continue
            seq = a.query_sequence
            if a.is_reverse:
                seq = seq[::-1].translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))
            out.write(">%s\n%s\n" % (a.query_name, seq))
            seen.add(a.query_name)
            n += 1
    return n


def truth_counts_from_rsem_reads(reads_r1, rsem_transcripts_fa, out_tsv):
    """Per-transcript read(-pair) counts from RSEM read names `<rid>_<dir>_<sid>_<pos>_<ins>` (sid: 1-based index)."""
    order = []
    with pysam.FastxFile(rsem_transcripts_fa) as fh:
        for rec in fh:
            order.append(rec.name)
    counts = [0] * (len(order) + 1)
    with pysam.FastxFile(reads_r1) as fh:
        for rec in fh:
            counts[int(rec.name.split("/")[0].split("_")[2])] += 1
    with open(out_tsv, "w") as f:
        f.write("transcript_id\tcount\n")
        for i, t in enumerate(order, 1):
            f.write("%s\t%d\n" % (t, counts[i]))
    return {"transcripts": len(order), "reads": sum(counts), "noise_reads": counts[0]}


def read_abundance(path):
    """kallisto abundance.tsv (target_id, est_counts) or salmon quant.sf (Name, NumReads)."""
    with open(path) as f:
        head = f.readline().rstrip("\n").split("\t")
        name_col = head.index("target_id") if "target_id" in head else head.index("Name")
        cnt_col = head.index("est_counts") if "est_counts" in head else head.index("NumReads")
        return {v[name_col]: float(v[cnt_col]) for v in (l.rstrip("\n").split("\t") for l in f)}


def assess_quant(sam_path, abundance, truth_counts, min_ref_frac=0.5):
    """Assign each catalogue sequence to its best truth transcript (largest aligned ref span, >= min_ref_frac of
    the truth length), sum estimated counts per truth transcript, correlate with true counts over all truth
    transcripts present in the alignment reference set (missing estimates = 0)."""
    from scipy.stats import pearsonr, spearmanr
    sam = pysam.AlignmentFile(sam_path, "r")
    ref_len = dict(zip(sam.references, sam.lengths))
    best = {}
    for a in sam:
        if a.is_unmapped:
            continue
        span = a.reference_length
        if span < min_ref_frac * ref_len[a.reference_name]:
            continue
        if a.query_name not in best or span > best[a.query_name][1]:
            best[a.query_name] = (a.reference_name, span)
    est = defaultdict(float)
    assigned = 0.0
    for q, (t, _) in best.items():
        c = abundance.get(q, 0.0)
        est[t] += c
        assigned += c
    truth = [t for t in ref_len if t in truth_counts]
    x = [truth_counts[t] for t in truth]
    y = [est.get(t, 0.0) for t in truth]
    import math
    lx = [math.log1p(v) for v in x]
    ly = [math.log1p(v) for v in y]
    total_est = sum(abundance.values())
    det = [(a, b) for a, b in zip(x, y) if b > 0]   # detected only: quantification accuracy without the capture term
    return {
        "truth_transcripts": len(truth),
        "truth_with_estimate": len(det),
        "spearman": round(spearmanr(x, y).statistic, 4),
        "spearman_detected": round(spearmanr(*zip(*det)).statistic, 4) if len(det) > 2 else None,
        "pearson_log1p": round(pearsonr(lx, ly).statistic, 4),
        "est_counts_total": round(total_est, 1),
        "est_counts_assigned_to_truth_pct": round(100.0 * assigned / total_est, 2) if total_est else 0.0,
    }


def assess_frame(fasta, min_len=90):
    """Coding orientation check: a complete CDS (len % 3 == 0) should translate without internal stops on the
    forward strand. Counts sequences clean only on the forward strand vs only on the reverse complement."""
    from Bio.Seq import Seq
    fwd = rev = both = neither = skipped = 0
    with pysam.FastxFile(fasta) as fh:
        for rec in fh:
            s = rec.sequence.upper()
            if len(s) < min_len or len(s) % 3:
                skipped += 1
                continue
            f_ok = "*" not in str(Seq(s).translate(table=11))[:-1]
            r_ok = "*" not in str(Seq(s).reverse_complement().translate(table=11))[:-1]
            if f_ok and r_ok:
                both += 1
            elif f_ok:
                fwd += 1
            elif r_ok:
                rev += 1
            else:
                neither += 1
    n = fwd + rev + both + neither
    return {"checked": n, "skipped_not_multiple_of_3_or_short": skipped,
            "forward_only": fwd, "reverse_only": rev, "both": both, "neither": neither,
            "reverse_only_pct": round(100.0 * rev / n, 2) if n else 0.0}


def assess_realquant(genome, gff, reads1, reads2, abundance, threads, tmp, keep_bam=None, fc_strand=0):
    """Real-data quantification check (paper: Spearman vs Prodigal + minimap2 + featureCounts): map metaT reads to
    the metaG assembly (minimap2 -ax sr), count read pairs per CDS with featureCounts (-s fc_strand: 0 unstranded,
    1 forward, 2 reverse; match the library), and correlate with the pipeline's estimates for CDS IDs present in
    both, also separately for complete and partial CDS (GFF 'partial=00' vs other, prodigal-style)."""
    from scipy.stats import spearmanr
    clean_gff = os.path.join(tmp, "cds.gff")
    partial = {}
    with open(gff) as fi, open(clean_gff, "w") as fo:
        for line in fi:
            if line.startswith("##FASTA"):
                break
            if not line.startswith("#") and line.count("\t") >= 8:
                fo.write(line)
                attrs = dict(kv.split("=", 1) for kv in line.rstrip("\n").split("\t")[8].split(";") if "=" in kv)
                if "ID" in attrs and "partial" in attrs:
                    partial[attrs["ID"]] = attrs["partial"] != "00"
    bam = keep_bam or os.path.join(tmp, "metat_vs_metag.bam")
    mm = subprocess.Popen(["minimap2", "-ax", "sr", "-t", str(threads), genome, reads1] + ([reads2] if reads2 else []),
                          stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    subprocess.run(["samtools", "sort", "-@", "4", "-o", bam, "-"], stdin=mm.stdout, check=True,
                   stderr=subprocess.DEVNULL)
    mm.wait()
    fc_out = os.path.join(tmp, "fc.txt")
    cmd = ["featureCounts", "-T", str(threads), "-s", str(fc_strand), "-t", "CDS", "-g", "ID", "-a", clean_gff, "-o", fc_out]
    if reads2:
        cmd += ["-p", "--countReadPairs"]
    subprocess.run(cmd + [bam], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    fc = {}
    with open(fc_out) as f:
        for line in f:
            if line.startswith("#") or line.startswith("Geneid"):
                continue
            v = line.rstrip("\n").split("\t")
            fc[v[0]] = float(v[-1])
    assigned = total = 0
    with open(fc_out + ".summary") as f:
        for line in f:
            if line.startswith("Status"):
                continue
            k, v = line.split("\t")[:2]
            total += int(v)
            assigned += int(v) if k == "Assigned" else 0
    common = sorted(set(fc) & set(abundance))

    def rho(ids):
        return round(spearmanr([fc[k] for k in ids], [abundance[k] for k in ids]).statistic, 4) if len(ids) > 2 else None

    res = {"cds_in_gff": len(fc), "catalogue_entries": len(abundance), "common_ids": len(common),
           "featurecounts_strand": fc_strand,
           "featurecounts_assigned_pct": round(100.0 * assigned / total, 2) if total else 0.0,
           "spearman_vs_featurecounts": rho(common)}
    if partial:
        complete = [k for k in common if not partial.get(k, False)]
        part = [k for k in common if partial.get(k, False)]
        res.update(common_complete=len(complete), spearman_complete=rho(complete),
                   common_partial=len(part), spearman_partial=rho(part))
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    rq = sub.add_parser("realquant", help="real data: Spearman of estimates vs minimap2+featureCounts per CDS")
    rq.add_argument("--genome", required=True, help="metaG assembly the CDS were predicted on")
    rq.add_argument("--gff", required=True, help="CDS annotation of the metaG assembly (ID attribute = catalogue IDs)")
    rq.add_argument("--reads1", required=True)
    rq.add_argument("--reads2")
    rq.add_argument("--abundance", required=True, help="kallisto abundance.tsv or salmon quant.sf")
    rq.add_argument("--threads", type=int, default=8)
    rq.add_argument("--out")
    rq.add_argument("--keep-bam")
    rq.add_argument("--fc-strand", type=int, default=0, choices=[0, 1, 2],
                    help="featureCounts -s: 0 unstranded, 1 forward (ISF), 2 reverse (ISR); match the library")
    tc = sub.add_parser("truth-counts", help="true counts from RSEM-simulated read names")
    tc.add_argument("--reads", required=True, help="R1 FASTQ of the RSEM simulation")
    tc.add_argument("--rsem-transcripts", required=True, help="rsem_data/RSEM.reference.transcripts.fa")
    tc.add_argument("--out", required=True)
    q = sub.add_parser("quant", help="quantification accuracy vs truth counts")
    q.add_argument("--abundance", required=True, help="kallisto abundance.tsv or salmon quant.sf")
    q.add_argument("--assembly", help="catalogue FASTA that was quantified")
    q.add_argument("--truth", help="truth transcripts FASTA")
    q.add_argument("--sam", help="precomputed SAM (truth as reference, catalogue as query)")
    q.add_argument("--truth-counts", required=True, help="TSV transcript_id<TAB>count (truth-counts output)")
    q.add_argument("--preset", default="map-pb")
    fr = sub.add_parser("frame", help="coding-orientation check of catalogue sequences")
    fr.add_argument("--fasta", required=True)
    fr.add_argument("--out")
    for p in (q,):
        p.add_argument("--threads", type=int, default=8)
        p.add_argument("--out")
        p.add_argument("--keep-sam")
    c = sub.add_parser("capture")
    c.add_argument("--truth", help="true (expressed) transcripts FASTA")
    c.add_argument("--assembly", help="assembled sequences FASTA")
    c.add_argument("--sam", help="precomputed SAM (truth as reference) instead of running minimap2")
    c.add_argument("--preset", default="map-pb", help="minimap2 preset (paper: map-pb)")
    m = sub.add_parser("misassembly")
    m.add_argument("--genomes", nargs="+", help="reference genome FASTAs, one file per genome")
    m.add_argument("--assembly")
    m.add_argument("--sam", help="precomputed SAM against the concatenated genomes")
    m.add_argument("--preset", default="map-pb")  # as in the v1 baseline
    m.add_argument("--min-gap", type=int, default=1000)
    s = sub.add_parser("sam2fasta")
    s.add_argument("--sam", required=True)
    s.add_argument("--out", required=True)
    for p in (c, m):
        p.add_argument("--threads", type=int, default=8)
        p.add_argument("--out", help="write metrics JSON here (default: stdout)")
        p.add_argument("--keep-sam", help="save the generated SAM here")
    args = ap.parse_args()

    if args.cmd == "sam2fasta":
        print("%d sequences written" % sam2fasta(args.sam, args.out), file=sys.stderr)
        return 0
    if args.cmd == "truth-counts":
        print(json.dumps(truth_counts_from_rsem_reads(args.reads, args.rsem_transcripts, args.out)))
        return 0

    with tempfile.TemporaryDirectory() as tmp:
        sam = getattr(args, "sam", None)
        if args.cmd == "frame":
            res = assess_frame(args.fasta)
        elif args.cmd == "realquant":
            res = assess_realquant(args.genome, args.gff, args.reads1, args.reads2, read_abundance(args.abundance),
                                   args.threads, tmp, args.keep_bam, args.fc_strand)
        elif args.cmd == "quant":
            if not sam:
                sam = args.keep_sam or os.path.join(tmp, "quant.sam")
                run_minimap2(args.truth, args.assembly, sam, args.threads, args.preset)
            tcounts = {}
            with open(args.truth_counts) as f:
                for line in f:
                    v = line.rstrip("\n").split("\t")
                    if v[0] != "transcript_id":
                        tcounts[v[0]] = float(v[1])
            res = assess_quant(sam, read_abundance(args.abundance), tcounts)
        elif args.cmd == "capture":
            if not sam:
                sam = args.keep_sam or os.path.join(tmp, "capture.sam")
                run_minimap2(args.truth, args.assembly, sam, args.threads, args.preset)
            res = assess_capture(sam)
        else:
            c2g = load_contig2genome(args.genomes)
            if not sam:
                ref = os.path.join(tmp, "genomes.fa")
                with open(ref, "w") as out:
                    for g in args.genomes:
                        with pysam.FastxFile(g) as fh:
                            for rec in fh:
                                out.write(">%s\n%s\n" % (rec.name, rec.sequence))
                sam = args.keep_sam or os.path.join(tmp, "genomes.sam")
                run_minimap2(ref, args.assembly, sam, args.threads, args.preset, extra=("-Y",))
            res = assess_misassembly(sam, c2g, args.min_gap)
    text = json.dumps(res, indent=2)
    if args.out:
        with open(args.out, "w") as f:
            f.write(text + "\n")
    else:
        print(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
