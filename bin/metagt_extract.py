#!/usr/bin/env python3
"""metaGT transcript extraction ("correction"; plan D13, 1d).

Takes one group's transcripts aligned to its metagenome contigs (sorted, indexed BAM), the contigs and their gene
annotation (GFF), and decides what goes into the gene catalogue:

1. CDS coverage: union of aligned reference blocks (CIGAR M/=/X) of the passing alignments over each CDS.
   Passing = primary or supplementary, identity >= --aln-min-identity (from NM), MAPQ >= --aln-min-mapq,
   aligned length >= --aln-min-len. In stranded groups only sense alignments count.
2. Selection: CDS with coverage >= --cds-min-coverage. They are written in coding orientation (fixes C13).
   Partial CDS (running off a contig end) shorter than --min-partial-cds-len are never selected ("short partial").
   With --orf-short-partial, the transcript bases aligned to them are ORF-called like metaG-absent ones in step 3
   (they are still reported as metaG-unexplained), so the transcript, not the gene fragment, represents the gene.
3. Per-segment accounting (C2, H3): every transcript base is
   (a) explained       - aligned inside a selected CDS,
   (b) metaG-unexplained - aligned to the metagenome but not inside a selected CDS,
   (c) metaG-absent    - not aligned (soft/hard clips, gaps between alignments, unaligned transcripts).
   Segments of class (c) >= --min-unexplained-len go to ORF calling (the paper's unaligned-only rule, per segment).
   Class (b) segments are only reported, unless --orf-metag-unexplained.
4. Contig edges: when an alignment reaches a contig end, overlaps a CDS that is partial at that end, and the
   transcript continues past the end by >= --min-unexplained-len, the whole transcript goes to ORF calling and the
   pair is listed in <prefix>.edge.tsv with the CDS coordinates and strand on the assembled transcript.
Transcripts sent to ORF calling must also pass --min-transcript-len and, when the header carries a SPAdes-style
coverage ('_cov_<x>'), --min-transcript-cov.

Outputs (<prefix>.*): cds.fna, cds.tsv (all CDS with any coverage), orf_input.fa, transcripts.tsv, edge.tsv,
summary.tsv. Coordinates in the tables are 1-based inclusive.
"""
import argparse
import bisect
import gzip
import re
import sys
from collections import defaultdict

import pysam

COMPLEMENT = str.maketrans("ACGTRYKMBVDHNacgtrykmbvdhn", "TGCAYRMKVBHDNtgcayrmkvbhdn")
STOPS = {"TAA", "TAG", "TGA"}
STOPS_BY_TABLE = {4: {"TAA", "TAG"}, 25: {"TAA", "TAG"}}  # genetic codes where TGA is not a stop (Mycoplasma, SR1)
MODEL_RE = re.compile(r'seqhdr="([^"]*)"')
TABLE_RE = re.compile(r"transl_table=([0-9]+)")
COV_RE = re.compile(r"_cov_([0-9]+(?:\.[0-9]+)?)")
EDGE_TOL = 3  # bp: an alignment or CDS within this distance of a contig end counts as reaching it


def open_text(path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    return gzip.open(path, "rt") if magic == b"\x1f\x8b" else open(path)


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def read_fasta(path):
    seqs = {}
    with pysam.FastxFile(path) as fh:
        for rec in fh:
            if rec.name in seqs:
                raise ValueError("%s: duplicate sequence ID '%s'" % (path, rec.name))
            seqs[rec.name] = rec.sequence.upper()
    return seqs


class Cds:
    __slots__ = ("gene_id", "contig", "start", "end", "strand", "phase", "table", "partial_left", "partial_right",
                 "intervals", "transcripts", "selected", "short_partial")

    def __init__(self, gene_id, contig, start, end, strand, phase, table, partial_left, partial_right):
        self.gene_id, self.contig, self.start, self.end = gene_id, contig, start, end  # 0-based half-open
        self.strand, self.phase, self.table = strand, phase, table
        self.partial_left, self.partial_right = partial_left, partial_right
        self.intervals, self.transcripts, self.selected, self.short_partial = [], set(), False, False

    @property
    def length(self):
        return self.end - self.start


def parse_attrs(field):
    attrs = {}
    for item in field.strip().strip(";").split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            attrs[k.strip()] = v.strip()
    return attrs


def read_gff(path, contig_lengths):
    """CDS features grouped by contig, sorted by start. IDs: the 'ID' attribute, else contig_start_end_strand.
    Genetic code: a feature's 'transl_table' attribute, else the contig's prodigal/pyrodigal '# Model Data' line, else 11."""
    by_contig, seen, contig_table, current = defaultdict(list), set(), {}, None
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("##FASTA"):
                break
            if line.startswith("# Sequence Data:"):
                m = MODEL_RE.search(line)
                current = m.group(1).split()[0] if m else None
                continue
            if line.startswith("# Model Data:") and current:
                m = TABLE_RE.search(line)
                if m:
                    contig_table[current] = int(m.group(1))
                continue
            if line.startswith("#") or not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) != 9 or cols[2] != "CDS":
                continue
            contig, start, end, strand = cols[0], int(cols[3]) - 1, int(cols[4]), cols[6]
            if contig not in contig_lengths:
                raise ValueError("GFF seqid '%s' is not a contig in the assembly" % contig)
            attrs = parse_attrs(cols[8])
            gene_id = attrs.get("ID") or "%s_%d_%d_%s" % (contig, start + 1, end, strand)
            if gene_id in seen:  # multi-segment CDS lines share an ID; keep the IDs unique
                gene_id = "%s_%d_%d" % (gene_id, start + 1, end)
            seen.add(gene_id)
            clen = contig_lengths[contig]
            partial = attrs.get("partial", "")
            if len(partial) == 2 and set(partial) <= {"0", "1"}:
                # prodigal/pyrodigal 'partial=LR': left/right end runs off the contig (contig coordinates)
                pl, pr = partial[0] == "1", partial[1] == "1"
            elif "start_range" in attrs or "end_range" in attrs:
                # GFF3 fuzzy ends (Prokka/Bakta); start/end are contig coordinates for both strands
                pl, pr = "start_range" in attrs, "end_range" in attrs
            else:
                # 'partial=true' or no information: a CDS touching a contig end is taken as truncated there
                pl, pr = start < EDGE_TOL, end > clen - EDGE_TOL
            phase = int(cols[7]) if cols[7] in ("0", "1", "2") else 0
            table = int(attrs["transl_table"]) if attrs.get("transl_table", "").isdigit() else contig_table.get(contig, 11)
            by_contig[contig].append(Cds(gene_id, contig, start, end, strand, phase, table, pl, pr))
    for cds_list in by_contig.values():
        cds_list.sort(key=lambda c: (c.start, c.end))
    return by_contig


def union_length(intervals):
    total, cur_s, cur_e = 0, None, None
    for s, e in sorted(intervals):
        if cur_e is None or s > cur_e:
            if cur_e is not None:
                total += cur_e - cur_s
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    if cur_e is not None:
        total += cur_e - cur_s
    return total


def merge(intervals):
    out = []
    for s, e in sorted(intervals):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [tuple(x) for x in out]


def subtract(span, covered):
    """Parts of [s, e) not in the (merged) covered intervals."""
    s, e = span
    out, pos = [], s
    for cs, ce in covered:
        if ce <= pos or cs >= e:
            continue
        if cs > pos:
            out.append((pos, cs))
        pos = max(pos, ce)
    if pos < e:
        out.append((pos, e))
    return out


class Alignment:
    """One passing alignment, with aligned blocks in forward-transcript coordinates."""
    __slots__ = ("tid", "contig", "reverse", "blocks", "qspan", "rstart", "rend", "clip_left", "clip_right")

    def __init__(self, aln, tlen):
        self.tid, self.contig, self.reverse = aln.query_name, aln.reference_name, aln.is_reverse
        q, r, blocks = 0, aln.reference_start, []
        for op, n in aln.cigartuples:
            if op in (0, 7, 8):  # M, =, X
                blocks.append((q, q + n, r, r + n))
                q, r = q + n, r + n
            elif op in (1, 4, 5):  # I, S, H: query bases (hard clips count: they are part of the transcript)
                q += n
            elif op in (2, 3):  # D, N
                r += n
        if q != tlen:
            raise ValueError("alignment of '%s' spans %d query bases but the transcript has %d" % (self.tid, q, tlen))
        # clipped/unaligned query length at the reference-left and reference-right ends of the alignment
        self.clip_left, self.clip_right = blocks[0][0], tlen - blocks[-1][1]
        self.rstart, self.rend = aln.reference_start, aln.reference_end
        if self.reverse:  # to forward transcript coordinates
            blocks = [(tlen - q1, tlen - q0, r0, r1) for q0, q1, r0, r1 in blocks]
        self.blocks = blocks
        self.qspan = (min(b[0] for b in blocks), max(b[1] for b in blocks))

    def query_interval(self, block, r0, r1):
        """Forward-transcript interval aligned to reference [r0, r1) inside one block."""
        q0, q1, b0, _ = block
        off, n = r0 - b0, r1 - r0
        if self.reverse:
            return (q1 - off - n, q1 - off)
        return (q0 + off, q0 + off + n)


def identity(aln):
    cols = sum(n for op, n in aln.cigartuples if op in (0, 1, 2, 7, 8))
    nm = aln.get_tag("NM") if aln.has_tag("NM") else 0
    return 1.0 - nm / cols if cols else 0.0


def overlaps_any(s, e, intervals):
    return any(cs < e and ce > s for cs, ce in intervals)


def overlapping(cds_list, starts, max_len, r0, r1):
    """CDS overlapping [r0, r1) from a start-sorted list (max_len = longest CDS on the contig)."""
    hi = bisect.bisect_left(starts, r1)
    lo = bisect.bisect_left(starts, r0 - max_len)
    return [c for c in cds_list[lo:hi] if c.end > r0]


def translates_cleanly(seq, phase, table=11):
    """No internal stop codon in the reading frame (the last codon may be a stop)."""
    stops = STOPS_BY_TABLE.get(table, STOPS)
    s = seq[phase:]
    codons = [s[i:i + 3] for i in range(0, len(s) - 2, 3)]
    return all(c not in stops for c in codons[:-1])


def extract(args):
    contigs = read_fasta(args.contigs)
    transcripts = read_fasta(args.transcripts)
    genes = read_gff(args.gff, {k: len(v) for k, v in contigs.items()})
    stranded = args.strandedness in ("forward", "reverse")
    bam = pysam.AlignmentFile(args.bam, "rb")
    missing = [c for c in bam.references if c not in contigs]
    if missing:
        raise ValueError("BAM reference '%s' is not in the contigs FASTA" % missing[0])

    stats = defaultdict(int)
    alignments = defaultdict(list)  # tid -> [Alignment]
    seen_tids = set()
    for aln in bam.fetch(until_eof=True):
        seen_tids.add(aln.query_name)
        if aln.is_unmapped or aln.is_secondary:
            continue
        stats["alignments_primary_or_supplementary"] += 1
        if aln.query_name not in transcripts:
            raise ValueError("BAM query '%s' is not in the transcripts FASTA" % aln.query_name)
        if aln.mapping_quality < args.aln_min_mapq or aln.query_alignment_length < args.aln_min_len \
                or identity(aln) < args.aln_min_identity:
            stats["alignments_filtered"] += 1
            continue
        alignments[aln.query_name].append(Alignment(aln, len(transcripts[aln.query_name])))
    unknown = seen_tids - set(transcripts)
    if unknown:
        raise ValueError("BAM query '%s' is not in the transcripts FASTA" % sorted(unknown)[0])

    # 1. CDS coverage
    index = {}
    for contig, cds_list in genes.items():
        index[contig] = ([c.start for c in cds_list], max(c.length for c in cds_list), cds_list)
    for tid, alns in alignments.items():
        for a in alns:
            if a.contig not in index:
                continue
            starts, max_len, cds_list = index[a.contig]
            for c in overlapping(cds_list, starts, max_len, a.rstart, a.rend):
                if stranded and a.reverse != (c.strand == "-"):
                    continue
                hit = False
                for _, _, r0, r1 in a.blocks:
                    s, e = max(r0, c.start), min(r1, c.end)
                    if s < e:
                        c.intervals.append((s, e))
                        hit = True
                if hit:
                    c.transcripts.add(tid)

    # 2. selection
    for cds_list in genes.values():
        for c in cds_list:
            c.short_partial = (c.partial_left or c.partial_right) and c.length < args.min_partial_cds_len
            c.selected = bool(c.intervals) and union_length(c.intervals) >= args.cds_min_coverage * c.length \
                and not c.short_partial

    # 3. + 4. per-transcript accounting and ORF input
    edge_rows, orf_records, trows = [], [], []
    for tid in transcripts:
        tlen = len(transcripts[tid])
        explained, aligned, released, cds_hits, edge_genes = [], [], [], set(), []
        for a in alignments.get(tid, []):
            aligned.append(a.qspan)
            if a.contig not in index:
                continue
            starts, max_len, cds_list = index[a.contig]
            clen = len(contigs[a.contig])
            for c in overlapping(cds_list, starts, max_len, a.rstart, a.rend):
                if stranded and a.reverse != (c.strand == "-"):
                    continue
                if c.selected:
                    for block in a.blocks:
                        s, e = max(block[2], c.start), min(block[3], c.end)
                        if s < e:
                            explained.append(a.query_interval(block, s, e))
                            cds_hits.add(c.gene_id)
                elif c.short_partial and args.orf_short_partial:
                    for block in a.blocks:
                        s, e = max(block[2], c.start), min(block[3], c.end)
                        if s < e:
                            released.append(a.query_interval(block, s, e))
                left_edge = a.rstart < EDGE_TOL and c.partial_left and c.start < EDGE_TOL and a.clip_left >= args.min_unexplained_len
                right_edge = a.rend > clen - EDGE_TOL and c.partial_right and c.end > clen - EDGE_TOL and a.clip_right >= args.min_unexplained_len
                if left_edge or right_edge:
                    proj = [a.query_interval(b, max(b[2], c.start), min(b[3], c.end)) for b in a.blocks
                            if max(b[2], c.start) < min(b[3], c.end)]
                    if proj:
                        strand = c.strand
                        if a.reverse:  # express the CDS strand in the same coordinates as the ORF
                            strand = {"+": "-", "-": "+"}.get(strand, strand)
                        edge_genes.append((c.gene_id, min(p[0] for p in proj), max(p[1] for p in proj), strand))
        explained_m = merge(explained)
        aligned_m = merge(aligned)
        absent = subtract((0, tlen), aligned_m)
        unexplained = [seg for span in aligned_m for seg in subtract(span, explained_m)]
        # --orf-short-partial: bases over short partial CDS (still reported as metaG-unexplained) are ORF-called
        # together with the metaG-absent ones, unless a selected CDS explains them
        released_m = merge([seg for span in merge(released) for seg in subtract(span, explained_m)])
        orf_candidates = merge(absent + released_m)
        m = COV_RE.search(tid)
        cov = float(m.group(1)) if m else None
        eligible = tlen >= args.min_transcript_len and (cov is None or cov >= args.min_transcript_cov)
        segs = []
        if eligible and edge_genes:
            segs = [(0, tlen, "edge")]
            for gene_id, q0, q1, strand in edge_genes:
                edge_rows.append((tid, gene_id, q0 + 1, q1, strand))
        elif eligible:
            segs = [(s, e, "metaG_absent" if not overlaps_any(s, e, released_m) else "short_partial")
                    for s, e in orf_candidates if e - s >= args.min_unexplained_len]
            if args.orf_metag_unexplained:
                segs += [(s, e, "metaG_unexplained") for s, e in unexplained if e - s >= args.min_unexplained_len]
            segs.sort()
        for s, e, cls in segs:
            name = tid if (s, e) == (0, tlen) else "%s:%d-%d" % (tid, s + 1, e)
            orf_records.append((name, transcripts[tid][s:e], cls))
        trows.append((tid, tlen, "" if cov is None else cov, len(alignments.get(tid, [])),
                      union_length(explained_m), union_length(unexplained), union_length(absent),
                      ",".join(sorted(cds_hits)), ",".join("%d-%d:%s" % (s + 1, e, cls) for s, e, cls in segs)))
        stats["transcripts"] += 1
        stats["transcripts_aligned"] += bool(alignments.get(tid))
        stats["transcripts_to_orf_calling"] += bool(segs)
        stats["bp_explained"] += union_length(explained_m)
        stats["bp_metag_unexplained"] += union_length(unexplained)
        stats["bp_metag_absent"] += union_length(absent)
        stats["bp_short_partial_released"] += union_length(released_m)

    # outputs
    p = args.prefix
    n_sel = 0
    with open(p + ".cds.fna", "w") as fna, open(p + ".cds.tsv", "w") as tsv:
        tsv.write("gene_id\tcontig\tstart\tend\tstrand\tlength\tpartial\tcovered_fraction\tselected\t"
                  "n_transcripts\ttranslates\ttransl_table\ttranscripts\n")
        for contig in sorted(genes):
            for c in genes[contig]:
                stats["cds"] += 1
                if not c.intervals:
                    continue
                frac = union_length(c.intervals) / c.length
                seq = contigs[contig][c.start:c.end]
                if c.strand == "-":
                    seq = revcomp(seq)
                ok = translates_cleanly(seq, c.phase, c.table)
                partial = "%d%d" % (c.partial_left, c.partial_right)
                tsv.write("%s\t%s\t%d\t%d\t%s\t%d\t%s\t%.4f\t%s\t%d\t%s\t%d\t%s\n" % (
                    c.gene_id, contig, c.start + 1, c.end, c.strand, c.length, partial, frac,
                    "yes" if c.selected else ("short_partial" if c.short_partial else "no"), len(c.transcripts),
                    "yes" if ok else "no", c.table,
                    ",".join(sorted(c.transcripts))))
                stats["cds_covered"] += 1
                stats["cds_short_partial"] += c.short_partial
                if c.selected:
                    n_sel += 1
                    fna.write(">%s %s:%d-%d(%s) covered=%.4f partial=%s phase=%d transl_table=%d\n%s\n" % (
                        c.gene_id, contig, c.start + 1, c.end, c.strand, frac, partial, c.phase, c.table, seq))
    stats["cds_selected"] = n_sel
    with open(p + ".orf_input.fa", "w") as fh:
        for name, seq, cls in orf_records:
            fh.write(">%s class=%s\n%s\n" % (name, cls, seq))
            stats["orf_input_" + cls] += 1
    with open(p + ".transcripts.tsv", "w") as fh:
        fh.write("transcript\tlength\tcoverage\tn_alignments\texplained_bp\tmetag_unexplained_bp\tmetag_absent_bp\t"
                 "cds\torf_segments\n")
        for row in trows:
            fh.write("\t".join(str(x) for x in row) + "\n")
    with open(p + ".edge.tsv", "w") as fh:
        fh.write("transcript\tgene_id\tcds_start_on_transcript\tcds_end_on_transcript\tcds_strand_on_transcript\n")
        for row in edge_rows:
            fh.write("\t".join(str(x) for x in row) + "\n")
    with open(p + ".summary.tsv", "w") as fh:
        for k in sorted(stats):
            fh.write("%s\t%d\n" % (k, stats[k]))
    return stats


def parse_args(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bam", required=True, help="transcripts aligned to contigs (sorted, indexed)")
    ap.add_argument("--contigs", required=True, help="metagenome contigs FASTA")
    ap.add_argument("--gff", required=True, help="CDS annotation of the contigs")
    ap.add_argument("--transcripts", required=True, help="transcripts FASTA (the BAM queries)")
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--strandedness", default="unstranded", choices=["auto", "unstranded", "forward", "reverse"],
                    help="forward/reverse: transcripts are in sense orientation and only sense alignments count")
    ap.add_argument("--cds-min-coverage", type=float, default=0.5)
    ap.add_argument("--aln-min-identity", type=float, default=0.0)
    ap.add_argument("--aln-min-mapq", type=int, default=0)
    ap.add_argument("--aln-min-len", type=int, default=0)
    ap.add_argument("--min-unexplained-len", type=int, default=300)
    ap.add_argument("--min-transcript-len", type=int, default=300)
    ap.add_argument("--min-transcript-cov", type=float, default=1.0)
    ap.add_argument("--min-partial-cds-len", type=int, default=0,
                    help="never select partial CDS (running off a contig end) shorter than this (nt); 0 = off")
    ap.add_argument("--orf-short-partial", action="store_true",
                    help="send transcript bases aligned to short partial CDS to ORF calling (as metaG-absent)")
    ap.add_argument("--orf-metag-unexplained", action="store_true",
                    help="also send metaG-aligned but unexplained segments to ORF calling (v1-like)")
    return ap.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    try:
        stats = extract(args)
    except (OSError, ValueError) as e:
        sys.stderr.write("metagt_extract.py: %s\n" % e)
        return 1
    sys.stderr.write("metagt_extract.py: %d CDS covered, %d selected; %d transcripts, %d sent to ORF calling\n" % (
        stats["cds_covered"], stats["cds_selected"], stats["transcripts"], stats["transcripts_to_orf_calling"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
