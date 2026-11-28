"""Tests for bin/metagt_prepare_assembly.py (run: pytest tests/python)."""
import gzip

from conftest import load_bin

pa = load_bin("metagt_prepare_assembly")


def write(path, text, gz=False):
    if gz:
        with gzip.open(path, "wt") as fh:
            fh.write(text)
    else:
        path.write_text(text)
    return str(path)


def read_fa(path):
    return dict(pa.read_fasta(path))


GFF_A = (
    "##gff-version 3\n##sequence-region c1 1 12\n"
    "c1\tpyrodigal\tCDS\t1\t9\t.\t+\t0\tID=c1_1\n"
    "##FASTA\n>c1\nACGTACGTACGT\n"
)


def test_single_input_keeps_ids_and_drops_descriptions(tmp_path):
    fa = write(tmp_path / "a.fa", ">c1 len=12 cov=3\nACGTAC\nGTACGT\n>c2\nTTTT\n")
    assert pa.prepare([("A", fa, None)], str(tmp_path / "out"), line_width=5) == []
    assert read_fa(str(tmp_path / "out.fa")) == {"c1": "ACGTACGTACGT", "c2": "TTTT"}
    assert (tmp_path / "out.fa").read_text().splitlines()[1] == "ACGTA"  # re-wrapped
    rows = (tmp_path / "out.contigs.tsv").read_text().splitlines()
    assert rows == ["contig\tsample\toriginal_id\tlength", "c1\tA\tc1\t12", "c2\tA\tc2\t4"]
    assert not (tmp_path / "out.gff").exists()


def test_gzipped_input(tmp_path):
    fa = write(tmp_path / "a.fa.gz", ">c1\nACGT\n", gz=True)
    assert pa.prepare([("A", fa, None)], str(tmp_path / "out")) == []
    assert read_fa(str(tmp_path / "out.fa")) == {"c1": "ACGT"}


def test_no_collision_keeps_ids(tmp_path):
    a = write(tmp_path / "a.fa", ">a1\nAC\n")
    b = write(tmp_path / "b.fa", ">b1\nGT\n")
    assert pa.prepare([("A", a, None), ("B", b, None)], str(tmp_path / "out")) == []
    assert list(read_fa(str(tmp_path / "out.fa"))) == ["a1", "b1"]


def test_collision_prefixes_all_ids_and_gff(tmp_path):
    a = write(tmp_path / "a.fa", ">c1\nACGTACGTACGT\n")
    b = write(tmp_path / "b.fa", ">c1\nGGGGCCCC\n>c2\nAAAA\n")
    ga = write(tmp_path / "a.gff", GFF_A)
    gb = write(tmp_path / "b.gff", "c2\tx\tCDS\t1\t3\t.\t-\t0\tID=g\n")
    assert pa.prepare([("A", a, ga), ("B", b, gb)], str(tmp_path / "out")) == []
    assert list(read_fa(str(tmp_path / "out.fa"))) == ["A__c1", "B__c1", "B__c2"]
    gff = (tmp_path / "out.gff").read_text().splitlines()
    assert gff[0] == "##gff-version 3"
    assert "##sequence-region A__c1 1 12" in gff
    feats = [line.split("\t")[0] for line in gff if not line.startswith("#")]
    assert feats == ["A__c1", "B__c2"]
    assert not any(line.startswith(">") or line == "ACGTACGTACGT" for line in gff)  # ##FASTA dropped


def test_same_sample_twice_gets_unique_labels(tmp_path):
    a = write(tmp_path / "a.fa", ">c1\nAC\n")
    b = write(tmp_path / "b.fa", ">c1\nGT\n")
    assert pa.prepare([("S", a, None), ("S", b, None)], str(tmp_path / "out")) == []
    assert list(read_fa(str(tmp_path / "out.fa"))) == ["S__c1", "S_2__c1"]


def test_errors_duplicate_empty_missing_seqid(tmp_path):
    dup = write(tmp_path / "dup.fa", ">c1\nAC\n>c1\nGT\n")
    empty = write(tmp_path / "empty.fa", "")
    ok = write(tmp_path / "ok.fa", ">c1\nACGT\n")
    bad_gff = write(tmp_path / "bad.gff", "cX\tx\tCDS\t1\t3\t.\t+\t0\tID=g\n")
    assert any("duplicate sequence ID 'c1'" in e for e in pa.prepare([("D", dup, None)], str(tmp_path / "o1")))
    assert any("has no sequences" in e for e in pa.prepare([("E", empty, None)], str(tmp_path / "o2")))
    errs = pa.prepare([("K", ok, bad_gff)], str(tmp_path / "o3"))
    assert any("1 GFF seqids are not in the assembly FASTA (e.g. cX)" in e for e in errs)


def test_error_mixed_gff_presence(tmp_path):
    a = write(tmp_path / "a.fa", ">a1\nAC\n")
    b = write(tmp_path / "b.fa", ">b1\nGT\n")
    ga = write(tmp_path / "a.gff", "a1\tx\tCDS\t1\t2\t.\t+\t0\tID=g\n")
    assert pa.prepare([("A", a, ga), ("B", b, None)], str(tmp_path / "out")) == [
        "either every input assembly of a group has a GFF or none does"
    ]


def test_cli_manifest_and_exit_code(tmp_path, capsys):
    a = write(tmp_path / "a.fa", ">a1\nAC\n")
    man = write(tmp_path / "m.tsv", "A\t%s\t-\n" % a)
    assert pa.main(["--manifest", man, "--prefix", str(tmp_path / "out")]) == 0
    bad = write(tmp_path / "bad.tsv", "A\t%s\n" % a)
    assert pa.main(["--manifest", bad, "--prefix", str(tmp_path / "x")]) == 1
    assert "expected 3 tab-separated fields" in capsys.readouterr().err
