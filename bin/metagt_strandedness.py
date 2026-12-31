#!/usr/bin/env python3
"""Reference for strandedness detection: a group's metagenome CDS in sense (coding) orientation.

Metatranscriptome reads of a stranded library map to these in one orientation only (salmon -l A then reports ISF or
ISR); reads of an unstranded library map half and half. The CDS come from the gene calls (pyrodigal or a provided
GFF) on the group's metagenome contigs, so they exist before the metatranscriptome is assembled.

- Contigs are taken longest first (SPAdes order for SPAdes output; provided assemblies may come in any order) until
  the CDS reach --max-bp, which keeps the salmon index small for large metagenomes; the longest contigs carry the
  most covered genes.
- CDS shorter than --min-len are skipped (salmon's k-mer index needs some length; short calls are often partial).
- CDS IDs are the GFF 'ID' attribute when present and unique, else <seqid>_<start>_<end>_<strand>.
Writes <prefix>.fna. Without any usable CDS it holds one placeholder sequence, so that salmon can still build an
index; detection then finds too few pairs and the sample is processed as unstranded.
"""
import argparse
import gzip
import sys

# reads of either orientation hardly map to this, so detection reports too few pairs
PLACEHOLDER = "ATGCGTACCTGAGGTCAATCGGATCCTTAGCAACGTGTCAGGCATTCGACTGAACGGTTCAAGCTAGTCCGATGCATTGGCAA" * 2
COMPLEMENT = str.maketrans("ACGTNacgtnRYKMBVDHrykmbvdh", "TGCANtgcanYRMKVBHDyrmkvbhd")


def open_text(path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    return gzip.open(path, "rt") if magic == b"\x1f\x8b" else open(path)


def read_fasta(path):
    """Return {id: sequence}; the ID is the first whitespace-delimited header token."""
    seqs, name, chunks = {}, None, []
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks)
                fields = line[1:].split()
                name, chunks = (fields[0] if fields else ""), []
            elif line and name is not None:
                chunks.append(line)
    if name is not None:
        seqs[name] = "".join(chunks)
    return seqs


def read_cds(path):
    """Return {seqid: [(start, end, strand, id or None), ...]} for the CDS features of a GFF (1-based, inclusive)."""
    cds = {}
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\r\n").split("\t")
            if len(f) < 9 or f[2] != "CDS":
                continue
            attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            cds.setdefault(f[0], []).append((int(f[3]), int(f[4]), f[6], attrs.get("ID")))
    return cds


def reverse_complement(seq):
    return seq.translate(COMPLEMENT)[::-1]


def reference(contigs, cds, max_bp, min_len):
    """Yield (id, sense sequence) for CDS of the longest contigs first, until max_bp is reached."""
    total, seen = 0, set()
    for seqid in sorted(contigs, key=lambda s: (-len(contigs[s]), s)):
        for start, end, strand, fid in sorted(cds.get(seqid, ())):
            if end - start + 1 < min_len or end > len(contigs[seqid]) or start < 1:
                continue
            seq = contigs[seqid][start - 1:end]
            if strand == "-":
                seq = reverse_complement(seq)
            elif strand != "+":
                continue  # no orientation, useless for strandedness
            name = fid if fid and fid not in seen else "%s_%d_%d_%s" % (seqid, start, end, "f" if strand == "+" else "r")
            if name in seen:
                continue
            seen.add(name)
            yield name, seq
            total += len(seq)
            if total >= max_bp:
                return


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--contigs", required=True, help="metagenome contigs (FASTA, may be gzipped)")
    ap.add_argument("--gff", required=True, help="gene calls on the contigs (GFF, may be gzipped)")
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--max-bp", type=int, default=100_000_000, help="stop after this many CDS bases [100 Mbp]")
    ap.add_argument("--min-len", type=int, default=150, help="skip shorter CDS [150]")
    args = ap.parse_args(argv)

    contigs = read_fasta(args.contigs)
    cds = read_cds(args.gff)
    missing = sorted(set(cds) - set(contigs))
    if missing:
        sys.exit("GFF seqids missing from the contigs: %s" % ", ".join(missing[:5]))
    n = bp = 0
    with open(args.prefix + ".fna", "w") as out:
        for name, seq in reference(contigs, cds, args.max_bp, args.min_len):
            out.write(">%s\n%s\n" % (name, seq))
            n += 1
            bp += len(seq)
        if not n:
            out.write(">no_cds_placeholder\n%s\n" % PLACEHOLDER)
    print("%d CDS, %d bp" % (n, bp), file=sys.stderr)


if __name__ == "__main__":
    main()
