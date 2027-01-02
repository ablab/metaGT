"""Tests for bin/metagt_extract.py with hand-built alignments (exact CIGARs, no aligner needed)."""
import random

import pysam
import pytest

from conftest import load_bin

ex = load_bin("metagt_extract")

STOPS = {"TAA", "TAG", "TGA"}
SENSE = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in STOPS]
rng = random.Random(11)


def rand_seq(n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def orf(n_codons):
    """A real coding sequence: ATG + sense codons + TAA."""
    return "ATG" + "".join(rng.choice(SENSE) for _ in range(n_codons - 2)) + "TAA"


def rc(s):
    return ex.revcomp(s)


def translate_ok(seq):
    codons = [seq[i:i + 3] for i in range(0, len(seq) - 2, 3)]
    return seq.startswith("ATG") and codons[-1] in STOPS and not any(c in STOPS for c in codons[:-1])


# ---- synthetic genome ---------------------------------------------------------------------------------------
# ctg1 (6000 bp): geneA + [200,1100), geneB - [1400,2000), geneC + [2300,3200), geneD + [3300,4200),
#                 geneE + [4500,5400). edge (1500 bp): geneF + [0,900), truncated at the contig start.
GENES = {"geneA": ("ctg1", 200, 1100, "+"), "geneB": ("ctg1", 1400, 2000, "-"), "geneC": ("ctg1", 2300, 3200, "+"),
         "geneD": ("ctg1", 3300, 4200, "+"), "geneE": ("ctg1", 4500, 5400, "+"), "geneF": ("edge", 0, 900, "+")}


def build_genome():
    ctg = list(rand_seq(6000))
    for name, (contig, s, e, strand) in GENES.items():
        if contig != "ctg1":
            continue
        cds = orf((e - s) // 3)
        ctg[s:e] = list(cds if strand == "+" else rc(cds))
    edge = orf(330)[90:] + rand_seq(1500 - 900)  # a CDS whose first 90 bp lie before the contig start
    return {"ctg1": "".join(ctg), "edge": edge}


GENOME = build_genome()
NOVEL_ORF = rand_seq(17) + orf(122) + rand_seq(17)  # 400 bp with a planted 122-codon ORF


def g(contig, s, e):
    return GENOME[contig][s:e]


@pytest.fixture
def case(tmp_path):
    """Return a runner: transcripts = {name: (sequence, [alignment dicts])} -> parsed outputs.
    fasta_override = {name: sequence or None} writes a different (or no) FASTA record than the aligned read."""

    def run(transcripts, *extra, fasta_override=None):
        (tmp_path / "contigs.fa").write_text("".join(">%s\n%s\n" % kv for kv in GENOME.items()))
        with open(tmp_path / "genes.gff", "w") as fh:
            fh.write("##gff-version 3\n")
            for name, (contig, s, e, strand) in GENES.items():
                partial = "10" if name == "geneF" else "00"
                fh.write("%s\ttest\tCDS\t%d\t%d\t.\t%s\t0\tID=%s;partial=%s\n" % (contig, s + 1, e, strand, name, partial))
        fasta = {n: v[0] for n, v in transcripts.items()}
        fasta.update(fasta_override or {})
        (tmp_path / "tr.fa").write_text("".join(">%s\n%s\n" % (n, v) for n, v in fasta.items() if v))
        header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": k, "LN": len(v)} for k, v in GENOME.items()]}
        refs = list(GENOME)
        with pysam.AlignmentFile(str(tmp_path / "u.bam"), "wb", header=header) as out:
            for name, (seq, alns) in transcripts.items():
                for a in alns or [{"flag": 4}]:
                    rec = pysam.AlignedSegment()
                    rec.query_name = name
                    flag = a.get("flag", 0)
                    stored = rc(seq) if flag & 16 else seq
                    if "hard" in a:  # hard-clipped bases are not stored
                        h0, h1 = a["hard"]
                        stored = stored[h0:len(stored) - h1]
                    rec.query_sequence = stored
                    rec.flag = flag
                    if flag & 4:
                        rec.reference_id, rec.reference_start = -1, -1
                    else:
                        rec.reference_id = refs.index(a.get("contig", "ctg1"))
                        rec.reference_start = a["pos"]
                        rec.mapping_quality = a.get("mapq", 60)
                        rec.cigarstring = a["cigar"]
                        rec.set_tag("NM", a.get("nm", 0))
                    out.write(rec)
        pysam.sort("-o", str(tmp_path / "a.bam"), str(tmp_path / "u.bam"))
        pysam.index(str(tmp_path / "a.bam"))
        prefix = str(tmp_path / "out")
        rc_ = ex.main(["--bam", str(tmp_path / "a.bam"), "--contigs", str(tmp_path / "contigs.fa"),
                       "--gff", str(tmp_path / "genes.gff"), "--transcripts", str(tmp_path / "tr.fa"),
                       "--prefix", prefix, *extra])
        if rc_ != 0:
            return None

        def table(suffix):
            lines = open(prefix + suffix).read().splitlines()
            cols = lines[0].split("\t")
            return {row.split("\t")[0]: dict(zip(cols, row.split("\t"))) for row in lines[1:]}

        return {
            "cds": table(".cds.tsv"),
            "tr": table(".transcripts.tsv"),
            "edge": [line.split("\t") for line in open(prefix + ".edge.tsv").read().splitlines()[1:]],
            "fna": dict(ex.read_fasta(prefix + ".cds.fna")),
            "orf": {r.name: (r.sequence, r.comment) for r in pysam.FastxFile(prefix + ".orf_input.fa")},
        }

    return run


def test_genome_genes_are_real_orfs():
    for name, (contig, s, e, strand) in GENES.items():
        if name != "geneF":
            seq = g(contig, s, e)
            assert translate_ok(seq if strand == "+" else rc(seq)), name


def test_full_cover_selected_and_explained(case):
    out = case({"t_full": (g("ctg1", 150, 1150), [{"pos": 150, "cigar": "1000M"}])})
    a = out["cds"]["geneA"]
    assert a["covered_fraction"] == "1.0000" and a["selected"] == "yes" and a["translates"] == "yes"
    assert out["fna"]["geneA"] == g("ctg1", 200, 1100)
    t = out["tr"]["t_full"]
    assert (t["explained_bp"], t["metag_unexplained_bp"], t["metag_absent_bp"]) == ("900", "100", "0")
    assert out["orf"] == {}


def test_fragments_union_coverage(case):
    out = case({
        "t_frag1": (g("ctg1", 4500, 4800), [{"pos": 4500, "cigar": "300M"}]),
        "t_frag2": (g("ctg1", 4900, 5250), [{"pos": 4900, "cigar": "350M"}]),
    })
    e = out["cds"]["geneE"]
    assert e["covered_fraction"] == "0.7222" and e["selected"] == "yes" and e["n_transcripts"] == "2"
    assert out["fna"]["geneE"] == g("ctg1", 4500, 5400)  # the full genomic CDS, not the fragments


def test_threshold_is_inclusive_and_configurable(case):
    tr = {"t_half": (g("ctg1", 2300, 2750), [{"pos": 2300, "cigar": "450M"}])}
    assert case(tr)["cds"]["geneC"]["selected"] == "yes"  # exactly 0.5
    assert case(tr, "--cds-min-coverage", "0.51")["cds"]["geneC"]["selected"] == "no"


def test_minus_strand_cds_in_coding_orientation(case):
    out = case({"t_rev": (rc(g("ctg1", 1350, 2050)), [{"pos": 1350, "cigar": "700M", "flag": 16}])})
    seq = out["fna"]["geneB"]
    assert seq == rc(g("ctg1", 1400, 2000)) and translate_ok(seq)  # C13 fixed


def test_operon_partner_below_threshold_is_not_orf_called(case):
    tr = {"t_operon": (g("ctg1", 2300, 3570), [{"pos": 2300, "cigar": "1270M"}])}
    out = case(tr)
    assert out["cds"]["geneC"]["selected"] == "yes" and out["cds"]["geneD"]["selected"] == "no"
    assert out["cds"]["geneD"]["covered_fraction"] == "0.3000"
    t = out["tr"]["t_operon"]
    assert (t["explained_bp"], t["metag_unexplained_bp"], t["metag_absent_bp"]) == ("900", "370", "0")
    assert out["orf"] == {}  # class (b) is dropped by default ...
    v1like = case(tr, "--orf-metag-unexplained")["orf"]  # ... and ORF-called on request
    assert list(v1like) == ["t_operon:901-1270"] and "class=metaG_unexplained" in v1like["t_operon:901-1270"][1]


def test_novel_tail_forward_and_reverse(case):
    seq = g("ctg1", 4500, 5100) + NOVEL_ORF
    out = case({
        "t_tail": (seq, [{"pos": 4500, "cigar": "600M400S"}]),
        "t_tail_rev": (rc(seq), [{"pos": 4500, "cigar": "600M400S", "flag": 16}]),
    })
    assert out["orf"]["t_tail:601-1000"][0] == NOVEL_ORF
    assert out["orf"]["t_tail_rev:1-400"][0] == rc(NOVEL_ORF)  # clip mapped to forward transcript coordinates
    assert out["tr"]["t_tail_rev"]["explained_bp"] == "600"


def test_supplementary_with_hard_clip(case):
    seq = g("ctg1", 200, 700) + g("ctg1", 2300, 2800)
    out = case({"t_chim": (seq, [
        {"pos": 200, "cigar": "500M500S"},
        {"pos": 2300, "cigar": "500H500M", "flag": 2048, "hard": (500, 0)},
    ])})
    t = out["tr"]["t_chim"]
    assert (t["explained_bp"], t["metag_unexplained_bp"], t["metag_absent_bp"]) == ("1000", "0", "0")
    assert set(t["cds"].split(",")) == {"geneA", "geneC"}


def test_identity_filter_rejects_homolog(case):
    tr = {"t_homolog": (g("ctg1", 2300, 3200), [{"pos": 2300, "cigar": "900M", "nm": 108}])}  # 88% identity
    assert case(tr)["cds"]["geneC"]["selected"] == "yes"
    out = case(tr, "--aln-min-identity", "0.95")
    assert "geneC" not in out["cds"]
    assert list(out["orf"]) == ["t_homolog"] and "class=metaG_absent" in out["orf"]["t_homolog"][1]


def test_secondary_ignored_and_mapq_filter(case):
    tr = {"t_sec": (g("ctg1", 4500, 5400), [{"pos": 4500, "cigar": "900M", "flag": 256}])}
    assert "geneE" not in case(tr)["cds"]
    tr = {"t_lowq": (g("ctg1", 4500, 5400), [{"pos": 4500, "cigar": "900M", "mapq": 3}])}
    assert case(tr)["cds"]["geneE"]["selected"] == "yes"
    assert "geneE" not in case(tr, "--aln-min-mapq", "10")["cds"]


def test_unaligned_transcripts_and_filters(case):
    out = case({
        "t_novel": (NOVEL_ORF + rand_seq(100), []),
        "t_short": (rand_seq(200), []),
        "NODE_9_length_500_cov_0.500000_g8_i0": (rand_seq(500), []),
        "NODE_7_length_500_cov_3.000000_g6_i0": (rand_seq(500), []),
    })
    assert set(out["orf"]) == {"t_novel", "NODE_7_length_500_cov_3.000000_g6_i0"}
    assert out["tr"]["t_novel"]["metag_absent_bp"] == "500"


def test_strandedness_counts_sense_only(case):
    tr = {"t_anti": (g("ctg1", 1350, 2050), [{"pos": 1350, "cigar": "700M"}])}  # sense of the contig, geneB is '-'
    assert case(tr)["cds"]["geneB"]["selected"] == "yes"  # unstranded: counts
    stranded = case(tr, "--strandedness", "reverse")
    assert "geneB" not in stranded["cds"]  # stranded: an antisense transcript does not make geneB expressed


@pytest.mark.parametrize("strand,reverse,projection", [
    ("+", False, ["401", "1200", "+"]),
    ("+", True, ["1", "800", "-"]),
    ("-", False, ["401", "1200", "-"]),
    ("-", True, ["1", "800", "+"]),
    (".", True, ["1", "800", "."]),
])
def test_contig_edge_partial_gene_sends_whole_transcript(case, monkeypatch, strand, reverse, projection):
    monkeypatch.setitem(GENES, "geneF", ("edge", 0, 900, strand))
    seq = NOVEL_ORF + g("edge", 0, 800)
    aln = {"contig": "edge", "pos": 0, "cigar": "400S800M", "flag": 16 if reverse else 0}
    out = case({"t_edge": (rc(seq) if reverse else seq, [aln])})
    assert out["cds"]["geneF"]["partial"] == "10" and out["cds"]["geneF"]["selected"] == "yes"
    assert list(out["orf"]) == ["t_edge"] and "class=edge" in out["orf"]["t_edge"][1]
    assert out["edge"] == [["t_edge", "geneF", *projection]]


def test_short_partial_cds_filter(case):
    # geneF (900 bp) runs off the contig start; the transcript lies inside the contig, so the edge rule does not fire
    tr = {"t_part": (g("edge", 0, 1300), [{"contig": "edge", "pos": 0, "cigar": "1300M"}]),
          "t_comp": (g("ctg1", 150, 1150), [{"pos": 150, "cigar": "1000M"}])}
    out = case(tr)
    assert out["cds"]["geneF"]["selected"] == "yes" and out["orf"] == {}
    out = case(tr, "--min-partial-cds-len", "1000")
    assert out["cds"]["geneF"]["selected"] == "short_partial" and "geneF" not in out["fna"]
    assert out["cds"]["geneA"]["selected"] == "yes"  # complete CDS are not affected by the length filter
    t = out["tr"]["t_part"]
    assert (t["explained_bp"], t["metag_unexplained_bp"], t["metag_absent_bp"]) == ("0", "1300", "0")
    assert out["orf"] == {}  # without --orf-short-partial the transcript part is dropped, as with any class (b)
    out = case(tr, "--min-partial-cds-len", "1000", "--orf-short-partial")
    assert list(out["orf"]) == ["t_part:1-900"] and "class=short_partial" in out["orf"]["t_part:1-900"][1]
    assert out["orf"]["t_part:1-900"][0] == g("edge", 0, 900)
    assert out["tr"]["t_part"]["metag_unexplained_bp"] == "1300"  # reporting classes are unchanged
    assert case(tr, "--min-partial-cds-len", "900")["cds"]["geneF"]["selected"] == "yes"  # length >= cut-off is kept


def test_short_partial_merges_with_adjacent_absent_segment(case):
    seq = g("edge", 0, 900) + NOVEL_ORF  # alignment ends inside the contig, so no edge rule
    out = case({"t_mix": (seq, [{"contig": "edge", "pos": 0, "cigar": "900M400S"}])},
               "--min-partial-cds-len", "1000", "--orf-short-partial")
    assert list(out["orf"]) == ["t_mix"] and "class=short_partial" in out["orf"]["t_mix"][1]
    out = case({"t_mix": (seq, [{"contig": "edge", "pos": 0, "cigar": "900M400S"}])}, "--min-partial-cds-len", "1000")
    assert list(out["orf"]) == ["t_mix:901-1300"] and "class=metaG_absent" in out["orf"]["t_mix:901-1300"][1]


def test_genetic_code_from_pyrodigal_model_line(tmp_path):
    """A code-4 gene (internal TGA = Trp) translates under table 4 but not 11; the table comes from '# Model Data'."""
    gene = "ATG" + "".join(rng.choice(SENSE) for _ in range(50)) + "TGA" + "".join(rng.choice(SENSE) for _ in range(50)) + "TAA"
    contig = rand_seq(100) + gene + rand_seq(100)
    (tmp_path / "c.fa").write_text(">m1\n%s\n>s1\n%s\n" % (contig, contig))
    (tmp_path / "g.gff").write_text(
        "##gff-version 3\n"
        '# Sequence Data: seqnum=1;seqlen=%d;seqhdr="m1 some description"\n' % len(contig)
        + '# Model Data: version=pyrodigal.v3.7.1;run_type=Metagenomic;model="x";transl_table=4;uses_sd=1\n'
        + "m1\tpyrodigal\tCDS\t101\t%d\t.\t+\t0\tID=m1_1;partial=00\n" % (100 + len(gene))
        + "s1\tpyrodigal\tCDS\t101\t%d\t.\t+\t0\tID=s1_1;partial=00\n" % (100 + len(gene)))
    genes = ex.read_gff(str(tmp_path / "g.gff"), {"m1": len(contig), "s1": len(contig)})
    m1, s1 = genes["m1"][0], genes["s1"][0]
    assert (m1.table, s1.table) == (4, 11)
    assert ex.translates_cleanly(gene, 0, m1.table) and not ex.translates_cleanly(gene, 0, s1.table)


def test_inconsistent_inputs_fail(case, capsys):
    tr = {"t_bad": (g("ctg1", 150, 750), [{"pos": 150, "cigar": "600M"}])}
    assert case(tr, fasta_override={"t_bad": g("ctg1", 150, 650)}) is None  # wrong transcripts FASTA
    assert "spans 600 query bases but the transcript has 500" in capsys.readouterr().err
    assert case(tr, fasta_override={"t_bad": None}) is None
    assert "BAM query 't_bad' is not in the transcripts FASTA" in capsys.readouterr().err
