#!/usr/bin/env python3
"""Merge one group's per-sample salmon results into count matrices.

Usage: metagt_merge_counts.py --catalogue <group>.catalogue.tsv --prefix <group> SAMPLE=salmon_dir [SAMPLE=dir ...]
Writes <prefix>.counts.tsv (NumReads) and <prefix>.tpm.tsv (rows = catalogue entries in catalogue order, columns =
samples sorted by name), and <prefix>.quant_summary.tsv (per sample: reads processed, mapping rate, library type
salmon used, its expected format and strand bias, inconsistent/orphan fragments, entries detected). Entries salmon did not report count 0.
"""
import argparse
import csv
import json
import os
import sys


def read_quant(path):
    with open(path) as fh:
        return {row["Name"]: (float(row["NumReads"]), float(row["TPM"])) for row in csv.DictReader(fh, delimiter="\t")}


def read_json(path):
    try:
        with open(path) as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return {}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--catalogue", required=True)
    ap.add_argument("--prefix", required=True)
    ap.add_argument("samples", nargs="+", help="SAMPLE=salmon output directory")
    args = ap.parse_args(argv)
    with open(args.catalogue) as fh:
        entries = [row["entry"] for row in csv.DictReader(fh, delimiter="\t")]
    samples = {}
    for item in args.samples:
        name, _, path = item.partition("=")
        if not path or name in samples:
            sys.stderr.write("metagt_merge_counts.py: bad or duplicate sample argument '%s'\n" % item)
            return 1
        samples[name] = path
    known = set(entries)
    quant, summary = {}, []
    for name in sorted(samples):
        q = read_quant(os.path.join(samples[name], "quant.sf"))
        unknown = set(q) - known
        if unknown:
            sys.stderr.write("metagt_merge_counts.py: sample %s has entries not in the catalogue (e.g. %s)\n"
                             % (name, sorted(unknown)[0]))
            return 1
        quant[name] = q
        meta = read_json(os.path.join(samples[name], "aux_info", "meta_info.json"))
        lib = read_json(os.path.join(samples[name], "lib_format_counts.json"))
        summary.append([name, meta.get("num_processed", ""), meta.get("num_mapped", ""),
                        "%.2f" % meta["percent_mapped"] if "percent_mapped" in meta else "",
                        ",".join(meta.get("library_types") or []), lib.get("expected_format", ""),
                        "%.3f" % lib["strand_mapping_bias"] if "strand_mapping_bias" in lib else "",
                        lib.get("num_frags_with_inconsistent_or_orphan_mappings", ""),
                        sum(1 for v in q.values() if v[0] > 0)])
    names = sorted(samples)
    for suffix, idx, fmt in ((".counts.tsv", 0, "%.3f"), (".tpm.tsv", 1, "%.4f")):
        with open(args.prefix + suffix, "w") as fh:
            fh.write("entry\t" + "\t".join(names) + "\n")
            for e in entries:
                fh.write(e + "\t" + "\t".join(fmt % quant[n].get(e, (0.0, 0.0))[idx] for n in names) + "\n")
    with open(args.prefix + ".quant_summary.tsv", "w") as fh:
        fh.write("sample\treads_processed\treads_mapped\tpercent_mapped\tlibrary_type\texpected_format\t"
                 "strand_mapping_bias\tfragments_inconsistent_or_orphan\tentries_detected\n")
        for row in summary:
            fh.write("\t".join(str(x) for x in row) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
