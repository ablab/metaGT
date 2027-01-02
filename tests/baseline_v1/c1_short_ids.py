#!/usr/bin/env python3
"""Work around bugs.md C1 (Prokka aborts on contig IDs > 37 chars) for the v1 baseline.

Truncates only the over-long IDs, dropping trailing coverage digits (NODE_14726_length_2768_cov_1123.502764 ->
NODE_14726_length_2768_cov_1123.50276). NODE numbers keep the IDs unique; everything else is copied verbatim.
Usage: c1_short_ids.py in.fasta out.fasta
"""
import sys

MAX = 37
seen, n = set(), 0
with open(sys.argv[1]) as fi, open(sys.argv[2], "w") as fo:
    for line in fi:
        if line.startswith(">"):
            cid = line[1:].split()[0]
            if len(cid) > MAX:
                cid, n = cid[:MAX], n + 1
            assert cid not in seen, "duplicate ID after truncation: " + cid
            seen.add(cid)
            line = ">" + cid + "\n"
        fo.write(line)
print("truncated %d of %d IDs" % (n, len(seen)), file=sys.stderr)
