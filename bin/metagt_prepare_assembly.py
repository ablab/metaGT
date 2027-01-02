#!/usr/bin/env python3
"""Normalise one group's assembly for metaGT: concatenate the inputs into one plain FASTA (+ GFF).

Inputs come from a TSV manifest, one line per input assembly:  sample <TAB> fasta[.gz] <TAB> gff[.gz] or '-'.
- Sequence IDs are the first whitespace-delimited header token; descriptions are dropped.
- If any ID occurs in more than one input, every ID of every input becomes '<sample>__<id>' (GFF seqids too).
  Duplicate IDs inside one input, empty inputs and GFF seqids missing from their FASTA are errors.
- Either all inputs have a GFF or none does (gene prediction then runs on the result).
- GFF: '##FASTA' sections are dropped (the FASTA is written separately); '##sequence-region' lines are renamed.
  Prodigal/Pyrodigal model translation tables are copied to CDS features lacking their own transl_table.
Writes <prefix>.fa, <prefix>.gff (when GFFs are given) and <prefix>.contigs.tsv (id, sample, original_id, length).
"""
import argparse
import gzip
import re
import sys

SEP = "__"
SEQHDR = re.compile(r'seqhdr="([^"\s]+)')
MODEL_TABLE = re.compile(r"\btransl_table=(\d+)\b")
FEATURE_TABLE = re.compile(r"(?:^|;)\s*transl_table\s*=([^;]*)")


def cds_attributes(attrs, model_table):
    """Keep a numeric feature table, fill it from the contig model, or return None if neither is available."""
    match = FEATURE_TABLE.search(attrs)
    if match and match.group(1).strip().isdigit():
        return attrs
    if not model_table:
        return None
    if match:  # replace a placeholder such as transl_table=. without duplicating the key
        return attrs[:match.start(1)] + model_table + attrs[match.end(1):]
    attrs = attrs.rstrip(";")
    return (attrs + ";" if attrs and attrs != "." else "") + "transl_table=" + model_table


def open_text(path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    return gzip.open(path, "rt") if magic == b"\x1f\x8b" else open(path)


def read_fasta(path):
    """Yield (id, sequence) with the sequence as one string."""
    name, chunks = None, []
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                fields = line[1:].split()
                if not fields:
                    raise ValueError("%s: empty FASTA header" % path)
                name, chunks = fields[0], []
            elif line:
                if name is None:
                    raise ValueError("%s: sequence before the first FASTA header" % path)
                chunks.append(line)
    if name is not None:
        yield name, "".join(chunks)


def read_manifest(path):
    entries = []
    with open(path) as fh:
        for n, line in enumerate(fh, 1):
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 3:
                raise ValueError("manifest line %d: expected 3 tab-separated fields" % n)
            sample, fasta, gff = fields
            entries.append((sample, fasta, None if gff in ("", "-") else gff))
    if not entries:
        raise ValueError("manifest is empty")
    return entries


def prepare(entries, prefix, line_width=80):
    """Return the list of errors (empty on success); writes the outputs."""
    with_gff = [gff is not None for _, _, gff in entries]
    if any(with_gff) and not all(with_gff):
        return ["either every input assembly of a group has a GFF or none does"]

    records, errors = [], []
    for sample, fasta, gff in entries:
        seqs, seen = [], set()
        for name, seq in read_fasta(fasta):
            if name in seen:
                errors.append("%s (%s): duplicate sequence ID '%s'" % (sample, fasta, name))
            seen.add(name)
            seqs.append((name, seq))
        if not seqs or not any(seq for _, seq in seqs):
            errors.append("%s (%s): assembly has no sequences" % (sample, fasta))
        records.append((sample, fasta, gff, seqs))
    if errors:
        return errors

    # one unique label per input (a sample may provide several assemblies: sample, sample_2, ...)
    counts, labelled = {}, []
    for sample, fasta, gff, seqs in records:
        counts[sample] = counts.get(sample, 0) + 1
        labelled.append((sample if counts[sample] == 1 else "%s_%d" % (sample, counts[sample]), fasta, gff, seqs))
    records = labelled
    owners = {}
    for label, _, _, seqs in records:
        for name, _ in seqs:
            owners.setdefault(name, set()).add(label)
    collision = any(len(labels) > 1 for labels in owners.values())
    rename = (lambda label, name: label + SEP + name) if collision else (lambda label, name: name)

    with open(prefix + ".fa", "w") as fa, open(prefix + ".contigs.tsv", "w") as tsv:
        tsv.write("contig\tsample\toriginal_id\tlength\n")
        for sample, _, _, seqs in records:
            for name, seq in seqs:
                new = rename(sample, name)
                fa.write(">%s\n" % new)
                for i in range(0, len(seq), line_width):
                    fa.write(seq[i:i + line_width] + "\n")
                tsv.write("%s\t%s\t%s\t%d\n" % (new, sample, name, len(seq)))

    if not any(with_gff):
        return []
    with open(prefix + ".gff", "w") as out:
        out.write("##gff-version 3\n")
        for sample, _, gff, seqs in records:
            ids = {name for name, _ in seqs}
            missing = set()
            # Resolve model comments against the original FASTA IDs, separately for each input GFF.
            tables, current = {}, None
            n_default = 0
            with open_text(gff) as fh:
                for line in fh:
                    if line.startswith("##FASTA"):
                        break
                    if line.startswith("# Sequence Data:"):
                        match = SEQHDR.search(line)
                        current = match.group(1) if match else None
                        continue
                    if line.startswith("# Model Data:") and current:
                        match = MODEL_TABLE.search(line)
                        if match:
                            tables[current] = match.group(1)
                        continue
                    if line.startswith("##sequence-region"):
                        parts = line.split()
                        if len(parts) >= 2 and parts[1] in ids:
                            parts[1] = rename(sample, parts[1])
                            out.write(" ".join(parts) + "\n")
                        continue
                    if line.startswith("#") or not line.strip():
                        continue
                    cols = line.rstrip("\n").split("\t")
                    if len(cols) != 9:
                        errors.append("%s (%s): GFF line without 9 columns: %s" % (sample, gff, line.strip()[:80]))
                        break
                    if cols[0] not in ids:
                        missing.add(cols[0])
                        continue
                    if cols[2] == "CDS":
                        attrs = cds_attributes(cols[8], tables.get(cols[0]))
                        if attrs is None:
                            # Leave unknown values unset. Extraction applies its default of 11.
                            n_default += 1
                        else:
                            cols[8] = attrs
                    cols[0] = rename(sample, cols[0])
                    out.write("\t".join(cols) + "\n")
            if n_default:
                print("%s (%s): No translation table for %d CDS. Assuming table 11." % (sample, gff, n_default))
            if missing:
                shown = ", ".join(sorted(missing)[:5])
                errors.append("%s (%s): %d GFF seqids are not in the assembly FASTA (e.g. %s)" % (sample, gff, len(missing), shown))
    return errors


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", required=True, help="TSV: sample, fasta, gff or '-'")
    ap.add_argument("--prefix", required=True, help="output prefix")
    args = ap.parse_args(argv)
    try:
        errors = prepare(read_manifest(args.manifest), args.prefix)
    except (OSError, ValueError) as e:
        errors = [str(e)]
    if errors:
        sys.stderr.write("metagt_prepare_assembly.py: input assembly check failed:\n  - " + "\n  - ".join(errors) + "\n")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
