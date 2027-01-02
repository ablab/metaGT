#!/usr/bin/env python3
"""metaGT gene catalogue for one group (plan 1d "Catalogue and outputs").

  prepare   Combine the selected metagenome CDS (metagt_extract.py) and the transcript ORFs (TransDecoder) into one
            FASTA for clustering. ORFs are renamed '<segment>.orfN'. Contig-edge rule: when a transcript listed in
            edge.tsv has a longer ORF containing the projected truncated CDS on the same strand, the ORF replaces
            the CDS (label metaT_ORF_extends_metaG). Opposite-strand extension candidates are excluded.
  finalize  Pick one representative per MMseqs2 cluster - a metagenome CDS whenever the cluster contains one (the
            longest), otherwise the clustering's representative - and write catalogue.fna, catalogue.faa,
            catalogue.tsv, members.tsv and tx2gene.tsv (entry -> entry, for salmon --geneMap). Proteins: CDS translated with their contig's genetic code; ORFs from
            TransDecoder's peptides.
Labels: metaG_CDS, metaT_ORF, metaT_ORF_extends_metaG.
"""
import argparse
import csv
import gzip
import re
import sys

BASES = "TCAG"
AA_11 = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODE = {11: dict(zip((a + b + c for a in BASES for b in BASES for c in BASES), AA_11))}
CODE[4] = dict(CODE[11], TGA="W")
CODE[25] = dict(CODE[11], TGA="G")
STARTS = {"ATG", "GTG", "TTG"}
TD_COORD_RE = re.compile(r"(\S+):(\d+)-(\d+)\(([+-])\)\s*$")
TD_TYPE_RE = re.compile(r"ORF type:(\S+)")
SEG_RE = re.compile(r"^(.*):(\d+)-(\d+)$")
TSV_COLS = ["entry", "label", "length_nt", "length_aa", "contig", "contig_sample", "start", "end", "strand", "partial",
            "transl_table", "covered_fraction", "supporting_transcripts", "transcript", "transcript_start",
            "transcript_end", "orf_type", "replaces", "cluster_size", "members"]


def open_text(path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    return gzip.open(path, "rt") if magic == b"\x1f\x8b" else open(path)


def read_fasta(path, with_header=False):
    """Ordered list of (id, sequence[, full header])."""
    out, name, header, chunks = [], None, None, []
    if not path:
        return out
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if name is not None:
                    out.append((name, "".join(chunks), header) if with_header else (name, "".join(chunks)))
                header = line[1:]
                name, chunks = header.split()[0], []
            elif line:
                chunks.append(line.strip())
    if name is not None:
        out.append((name, "".join(chunks), header) if with_header else (name, "".join(chunks)))
    return out


def translate(seq, table=11, phase=0, complete_start=True):
    code = CODE.get(table, CODE[11])
    s = seq.upper()[phase:]
    aa = [code.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3)]
    if aa and complete_start and s[:3] in STARTS:
        aa[0] = "M"
    if aa and aa[-1] == "*":
        aa.pop()
    return "".join(aa)


def header_fields(header):
    return dict(tok.split("=", 1) for tok in header.split()[1:] if "=" in tok)


def read_table(path):
    if not path:
        return []
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def parse_orf(name, header):
    """TransDecoder header -> segment, transcript, ORF interval on the transcript (1-based), strand, type."""
    m = TD_COORD_RE.search(header)
    if not m:
        raise ValueError("unexpected TransDecoder header: %s" % header[:120])
    segment, start, end, strand = m.group(1), int(m.group(2)), int(m.group(3)), m.group(4)
    lo, hi = min(start, end), max(start, end)
    s = SEG_RE.match(segment)
    transcript, offset = (s.group(1), int(s.group(2)) - 1) if s else (segment, 0)
    t = TD_TYPE_RE.search(header)
    suffix = name[len(segment):] if name.startswith(segment) else "." + name.rsplit(".", 1)[-1]
    new_id = segment + re.sub(r"^\.p(\d+)$", r".orf\1", suffix)
    return {"id": new_id, "segment": segment, "transcript": transcript, "transcript_start": lo + offset,
            "transcript_end": hi + offset, "strand": strand, "orf_type": t.group(1) if t else ""}


def resolve_edges(edges, cds_len, orf_info):
    """Exclude conflicting ORFs before deciding which selected CDS can be replaced."""
    by_transcript = {}
    for info in orf_info:
        by_transcript.setdefault(info["transcript"], []).append(info)

    candidates, conflicts = [], set()
    for row in edges:
        gene = row["gene_id"]
        if gene not in cds_len:
            continue
        if "cds_strand_on_transcript" not in row:
            raise ValueError("edge table lacks cds_strand_on_transcript. Rerun metagt_extract.py to regenerate it.")
        strand = row["cds_strand_on_transcript"]
        if strand not in ("+", "-"):
            continue
        q0, q1 = int(row["cds_start_on_transcript"]), int(row["cds_end_on_transcript"])
        matches = []
        for info in by_transcript.get(row["transcript"], []):
            if info["transcript_start"] <= q0 and info["transcript_end"] >= q1 and len(info["seq"]) > cds_len[gene]:
                if info["strand"] == strand:
                    matches.append(info)
                else:
                    conflicts.add(info["id"])
        if matches:
            candidates.append((gene, matches))

    # One ORF can span several edge projections. A conflict on any of them disqualifies it for all of them.
    drop_cds = set()
    for gene, matches in candidates:
        for info in matches:
            if info["id"] not in conflicts:
                info["label"], info["replaces"] = "metaT_ORF_extends_metaG", gene
                drop_cds.add(gene)
                break
    return drop_cds, conflicts


def prepare(args):
    cds = read_fasta(args.cds, with_header=True)
    orfs = read_fasta(args.orf_cds, with_header=True)
    peps = {name: seq for name, seq in read_fasta(args.orf_pep)}
    cds_len = {name: len(seq) for name, seq, _ in cds}
    entries = []

    orf_info = []
    for name, seq, header in orfs:
        info = parse_orf(name, header)
        info.update(seq=seq, pep=peps.get(name, "").rstrip("*"), label="metaT_ORF", replaces="")
        orf_info.append(info)
    drop_cds, conflicts = resolve_edges(read_table(args.edge), cds_len, orf_info)
    orf_info = [info for info in orf_info if info["id"] not in conflicts]

    with open(args.prefix + ".combined.fna", "w") as fna, open(args.prefix + ".entries.tsv", "w") as tsv:
        cols = ["entry", "label", "length_nt", "transl_table", "phase", "partial", "contig_coords", "covered_fraction",
                "transcript", "transcript_start", "transcript_end", "strand", "orf_type", "replaces", "protein"]
        tsv.write("\t".join(cols) + "\n")
        for name, seq, header in cds:
            if name in drop_cds:
                continue
            f = header_fields(header)
            coords = header.split()[1] if len(header.split()) > 1 else ""
            strand = "-" if coords.endswith("(-)") else "+"
            fna.write(">%s\n%s\n" % (name, seq))
            tsv.write("\t".join([name, "metaG_CDS", str(len(seq)), f.get("transl_table", "11"), f.get("phase", "0"),
                                 f.get("partial", ""), coords, f.get("covered", ""), "", "", "", strand, "", "",
                                 ""]) + "\n")
            entries.append(name)
        for info in orf_info:
            fna.write(">%s\n%s\n" % (info["id"], info["seq"]))
            tsv.write("\t".join([info["id"], info["label"], str(len(info["seq"])), "", "", "", "", "",
                                 info["transcript"], str(info["transcript_start"]), str(info["transcript_end"]),
                                 info["strand"], info["orf_type"], info["replaces"], info["pep"]]) + "\n")
            entries.append(info["id"])
    if len(set(entries)) != len(entries):
        raise ValueError("catalogue entry IDs are not unique")
    sys.stderr.write(f"metagt_catalogue.py prepare: {len(cds) - len(drop_cds)} metaG CDS "
                     f"({len(drop_cds)} replaced by longer transcript ORFs), {len(orf_info)} ORFs retained, "
                     f"{len(conflicts)} excluded for strand conflicts\n")


def finalize(args):
    entries = {row["entry"]: row for row in read_table(args.entries)}
    seqs = dict(read_fasta(args.combined))
    clusters = {}
    with open(args.clusters) as fh:
        for line in fh:
            if line.strip():
                rep, member = line.rstrip("\n").split("\t")[:2]
                clusters.setdefault(rep, []).append(member)
    clustered = {m for members in clusters.values() for m in members}
    for name in entries:  # anything MMseqs2 did not report stays a singleton
        if name not in clustered:
            clusters[name] = [name]
    missing = clustered - set(entries)
    if missing:
        raise ValueError("cluster member '%s' is not a catalogue candidate" % sorted(missing)[0])
    cds_rows = {r["gene_id"]: r for r in read_table(args.cds_table)}
    contig_sample = {r["contig"]: r["sample"] for r in read_table(args.contigs)}

    counts = {}
    with open(args.prefix + ".catalogue.fna", "w") as fna, open(args.prefix + ".catalogue.faa", "w") as faa, \
            open(args.prefix + ".catalogue.tsv", "w") as tsv, open(args.prefix + ".members.tsv", "w") as mem, \
            open(args.prefix + ".tx2gene.tsv", "w") as t2g:
        tsv.write("\t".join(TSV_COLS) + "\n")
        mem.write("member\tentry\n")
        final = []
        for rep, members in clusters.items():
            members = sorted(set(members))
            cds_members = [m for m in members if entries[m]["label"] == "metaG_CDS"]
            if cds_members:
                rep = max(cds_members, key=lambda m: (int(entries[m]["length_nt"]), m))
            final.append((rep, members))
        for rep, members in sorted(final):  # catalogue ordered by entry ID
            e = entries[rep]
            seq = seqs[rep]
            if e["label"] == "metaG_CDS":
                partial = e["partial"] or "00"  # left/right in contig coordinates; the start is right for '-' genes
                has_start = (partial[0] if e["strand"] != "-" else partial[1]) == "0"
                prot = translate(seq, int(e["transl_table"] or 11), int(e["phase"] or 0), complete_start=has_start)
            else:
                prot = e["protein"]
            fna.write(">%s\n%s\n" % (rep, seq))
            faa.write(">%s\n%s\n" % (rep, prot))
            r = cds_rows.get(rep, {})
            contig = r.get("contig", "")
            row = {
                "entry": rep, "label": e["label"], "length_nt": e["length_nt"], "length_aa": str(len(prot)),
                "contig": contig, "contig_sample": contig_sample.get(contig, ""), "start": r.get("start", ""),
                "end": r.get("end", ""), "strand": r.get("strand", e["strand"]), "partial": e["partial"],
                "transl_table": e["transl_table"], "covered_fraction": e["covered_fraction"],
                "supporting_transcripts": r.get("transcripts", e["transcript"]), "transcript": e["transcript"],
                "transcript_start": e["transcript_start"], "transcript_end": e["transcript_end"],
                "orf_type": e["orf_type"], "replaces": e["replaces"], "cluster_size": str(len(members)),
                "members": ",".join(members),
            }
            tsv.write("\t".join(row[c] for c in TSV_COLS) + "\n")
            for m in members:
                mem.write("%s\t%s\n" % (m, rep))
            t2g.write("%s\t%s\n" % (rep, rep))  # salmon --geneMap: quantify per catalogue entry
            counts[e["label"]] = counts.get(e["label"], 0) + 1
    with open(args.prefix + ".catalogue_summary.tsv", "w") as fh:
        fh.write("label\tentries\n")
        for label in ("metaG_CDS", "metaT_ORF", "metaT_ORF_extends_metaG"):
            fh.write("%s\t%d\n" % (label, counts.get(label, 0)))
    sys.stderr.write("metagt_catalogue.py finalize: %d entries (%s)\n" % (
        sum(counts.values()), ", ".join("%s %d" % kv for kv in sorted(counts.items()))))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("prepare")
    p.add_argument("--cds", required=True, help="selected metaG CDS (metagt_extract.py <prefix>.cds.fna)")
    p.add_argument("--orf-cds", help="TransDecoder .cds (absent when no segment went to ORF calling)")
    p.add_argument("--orf-pep", help="TransDecoder .pep")
    p.add_argument("--edge", help="metagt_extract.py <prefix>.edge.tsv")
    p.add_argument("--prefix", required=True)
    f = sub.add_parser("finalize")
    f.add_argument("--entries", required=True, help="prepare's <prefix>.entries.tsv")
    f.add_argument("--combined", required=True, help="prepare's <prefix>.combined.fna")
    f.add_argument("--clusters", required=True, help="MMseqs2 cluster TSV (representative, member)")
    f.add_argument("--cds-table", help="metagt_extract.py <prefix>.cds.tsv")
    f.add_argument("--contigs", help="contig provenance (metagt_prepare_assembly.py <prefix>.contigs.tsv)")
    f.add_argument("--prefix", required=True)
    args = ap.parse_args(argv)
    try:
        prepare(args) if args.cmd == "prepare" else finalize(args)
    except (OSError, ValueError, KeyError) as e:
        sys.stderr.write("metagt_catalogue.py %s: %s\n" % (args.cmd, e))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
