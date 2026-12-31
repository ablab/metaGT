"""Tests for bin/metagt_strandedness.py (run: pytest tests/python)."""
import gzip

import pytest

from conftest import load_bin

st = load_bin("metagt_strandedness")

# c1 (long): CDS + at 1-9 and - at 10-18; c2 (short): one CDS +
CONTIGS = ">c2 short\nATGAAATAA\n>c1\nATGCCCTAA" + "TTAGGGCAT" + "GGG\n"
GFF = (
    "##gff-version 3\n"
    "c1\tpyrodigal\tCDS\t1\t9\t.\t+\t0\tID=c1_1;partial=00\n"
    "c1\tpyrodigal\tCDS\t10\t18\t.\t-\t0\tID=c1_2\n"
    "c1\tpyrodigal\tgene\t1\t9\t.\t+\t.\tID=g1\n"
    "c2\tpyrodigal\tCDS\t1\t9\t.\t+\t0\tID=c2_1\n"
    "##FASTA\n>c1\nNNNN\n"
)


def write(path, text, gz=False):
    if gz:
        with gzip.open(path, "wt") as fh:
            fh.write(text)
    else:
        path.write_text(text)
    return str(path)


def run(tmp_path, contigs=CONTIGS, gff=GFF, extra=()):
    fa = write(tmp_path / "c.fa", contigs)
    gf = write(tmp_path / "g.gff", gff)
    st.main(["--contigs", fa, "--gff", gf, "--prefix", str(tmp_path / "out"), "--min-len", "1", *extra])
    return list(st.read_fasta(str(tmp_path / "out.fna")).items())


def test_sense_orientation_and_longest_contig_first(tmp_path):
    # minus-strand CDS is reverse-complemented to ATGCCCTAA; c1 (21 bp) comes before c2 (9 bp); 'gene' rows ignored
    assert run(tmp_path) == [("c1_1", "ATGCCCTAA"), ("c1_2", "ATGCCCTAA"), ("c2_1", "ATGAAATAA")]


def test_max_bp_stops_after_reaching_the_cap(tmp_path):
    assert [n for n, _ in run(tmp_path, extra=["--max-bp", "10"])] == ["c1_1", "c1_2"]


def test_without_usable_cds_a_placeholder_keeps_salmon_index_working(tmp_path):
    assert run(tmp_path, extra=["--min-len", "10"]) == [("no_cds_placeholder", st.PLACEHOLDER)]


def test_missing_or_duplicate_ids_are_made_unique(tmp_path):
    gff = "c1\tx\tCDS\t1\t9\t.\t+\t0\tID=cds1\nc1\tx\tCDS\t10\t18\t.\t-\t0\tID=cds1\nc2\tx\tCDS\t1\t9\t.\t+\t0\tName=a\n"
    assert [n for n, _ in run(tmp_path, gff=gff)] == ["cds1", "c1_10_18_r", "c2_1_9_f"]


def test_unoriented_and_out_of_range_cds_are_skipped(tmp_path):
    gff = "c1\tx\tCDS\t1\t9\t.\t.\t0\tID=a\nc1\tx\tCDS\t15\t30\t.\t+\t0\tID=b\nc2\tx\tCDS\t1\t9\t.\t+\t0\tID=c\n"
    assert [n for n, _ in run(tmp_path, gff=gff)] == ["c"]


def test_gzipped_inputs(tmp_path):
    fa = write(tmp_path / "c.fa.gz", CONTIGS, gz=True)
    gf = write(tmp_path / "g.gff.gz", GFF, gz=True)
    st.main(["--contigs", fa, "--gff", gf, "--prefix", str(tmp_path / "out"), "--min-len", "1"])
    assert len(st.read_fasta(str(tmp_path / "out.fna"))) == 3


def test_gff_seqid_missing_from_contigs_is_an_error(tmp_path):
    with pytest.raises(SystemExit):
        run(tmp_path, gff="cX\tx\tCDS\t1\t9\t.\t+\t0\tID=a\n")
