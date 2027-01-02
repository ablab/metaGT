"""Tests for bin/metagt_catalogue.py (prepare / finalize; MMseqs2 clusters are written by hand)."""
import pytest

from conftest import load_bin

cat = load_bin("metagt_catalogue")


def test_translate_codes_starts_and_phase():
    seq = "GTG" + "TGG" + "TGA" + "AAA" + "TAA"
    assert cat.translate(seq, 11) == "MW*K"                       # alternative start -> M, final stop dropped
    assert cat.translate(seq, 4) == "MWWK"                        # code 4: TGA = Trp
    assert cat.translate(seq, 11, complete_start=False) == "VW*K"  # truncated gene: no start codon
    assert cat.translate("A" + seq, 11, phase=1) == "MW*K"


def test_parse_transdecoder_header_with_segment_offset():
    header = ("tr7:201-800.p1 GENE.tr7:201-800~~tr7:201-800.p1  ORF type:internal (+),score=88.1 "
              "len:120 tr7:201-800:31-390(+)")
    info = cat.parse_orf("tr7:201-800.p1", header)
    assert info["id"] == "tr7:201-800.orf1" and info["transcript"] == "tr7"
    assert (info["transcript_start"], info["transcript_end"]) == (231, 590)
    assert info["orf_type"] == "internal" and info["strand"] == "+"


def write(path, text):
    path.write_text(text)
    return str(path)


def prepare_inputs(tmp_path, orf_len, edge_rows="tr1\tg1\t100\t399\t+\n", orf_strand="+"):
    cds = write(tmp_path / "cds.fna",
                ">g1 c1:1-300(+) covered=0.9000 partial=10 phase=0 transl_table=11\n" + "ATG" * 99 + "TAA\n"
                ">g2 c1:401-700(-) covered=1.0000 partial=00 phase=0 transl_table=4\n" + "ATG" + "TGA" * 98 + "TAA\n")
    orf_seq = "ATG" * (orf_len // 3 - 1) + "TAA"
    start, end = (11, 10 + orf_len) if orf_strand == "+" else (10 + orf_len, 11)
    orf = write(tmp_path / "td.cds", f">tr1.p1 GENE.tr1~~tr1.p1  ORF type:complete ({orf_strand}),score=1 "
                f"len:{orf_len // 3} tr1:{start}-{end}({orf_strand})\n{orf_seq}\n")
    pep = write(tmp_path / "td.pep", ">tr1.p1 x\n%s*\n" % ("M" * (orf_len // 3 - 1)))
    edge = write(tmp_path / "edge.tsv", "transcript\tgene_id\tcds_start_on_transcript\tcds_end_on_transcript\t"
                                         "cds_strand_on_transcript\n" + edge_rows)
    return ["--cds", cds, "--orf-cds", orf, "--orf-pep", pep, "--edge", edge]


def entries(prefix):
    rows = open(prefix + ".entries.tsv").read().splitlines()
    cols = rows[0].split("\t")
    return {r.split("\t")[0]: dict(zip(cols, r.split("\t"))) for r in rows[1:]}


@pytest.mark.parametrize("strand", ["+", "-"])
def test_prepare_edge_orf_replaces_truncated_cds(tmp_path, strand):
    prefix = str(tmp_path / "p")
    inputs = prepare_inputs(tmp_path, 600, f"tr1\tg1\t100\t399\t{strand}\n", strand)
    assert cat.main(["prepare", *inputs, "--prefix", prefix]) == 0
    e = entries(prefix)
    assert set(e) == {"g2", "tr1.orf1"}  # g1 replaced
    assert e["tr1.orf1"]["label"] == "metaT_ORF_extends_metaG" and e["tr1.orf1"]["replaces"] == "g1"
    assert e["g2"]["strand"] == "-" and e["g2"]["transl_table"] == "4"


@pytest.mark.parametrize("orf_strand,projected", [("+", "-"), ("-", "+")])
def test_conflicting_edge_orf_excluded_before_clustering(tmp_path, orf_strand, projected):
    prefix = str(tmp_path / "p")
    inputs = prepare_inputs(tmp_path, 600, f"tr1\tg1\t100\t399\t{projected}\n", orf_strand)
    assert cat.main(["prepare", *inputs, "--prefix", prefix]) == 0
    assert set(entries(prefix)) == {"g1", "g2"}
    assert set(dict(cat.read_fasta(prefix + ".combined.fna"))) == {"g1", "g2"}


@pytest.mark.parametrize("reverse_rows", [False, True])
def test_excluded_orf_cannot_remove_another_cds(tmp_path, reverse_rows):
    rows = ["tr1\tg1\t100\t399\t+\n", "tr1\tg2\t300\t599\t-\n"]
    inputs = prepare_inputs(tmp_path, 600, "".join(reversed(rows) if reverse_rows else rows))
    prefix = str(tmp_path / "p")
    assert cat.main(["prepare", *inputs, "--prefix", prefix]) == 0
    assert set(entries(prefix)) == {"g1", "g2"}


def test_exclusion_is_per_orf_and_keeps_a_compatible_alternative_on_the_same_transcript(tmp_path):
    inputs = prepare_inputs(tmp_path, 600, "tr1\tg1\t100\t399\t+\ntr1\tg2\t300\t599\t-\n")
    # The first ORF spans both projections. The second can replace g1 without spanning g2.
    with (tmp_path / "td.cds").open("a") as fh:
        fh.write(">tr1.p2 ORF type:complete tr1:100-402(+)\n" + "ATG" * 101 + "\n")
    prefix = str(tmp_path / "p")
    assert cat.main(["prepare", *inputs, "--prefix", prefix]) == 0
    e = entries(prefix)
    assert set(e) == {"g2", "tr1.orf2"}
    assert e["tr1.orf2"]["replaces"] == "g1"


def test_other_compatible_orf_can_still_replace_cds(tmp_path):
    inputs = prepare_inputs(tmp_path, 600, "tr1\tg1\t100\t399\t-\ntr2\tg1\t100\t399\t+\n")
    with (tmp_path / "td.cds").open("a") as fh:
        fh.write(">tr2.p1 ORF type:complete tr2:1-600(+)\n" + "ATG" * 200 + "\n")
    prefix = str(tmp_path / "p")
    assert cat.main(["prepare", *inputs, "--prefix", prefix]) == 0
    e = entries(prefix)
    assert set(e) == {"g2", "tr2.orf1"}
    assert e["tr2.orf1"]["replaces"] == "g1"


def test_unknown_strand_and_unselected_cds_do_not_trigger_replacement_or_exclusion(tmp_path):
    inputs = prepare_inputs(tmp_path, 600, "tr1\tg1\t100\t399\t.\ntr1\tother\t100\t399\t-\n")
    prefix = str(tmp_path / "p")
    assert cat.main(["prepare", *inputs, "--prefix", prefix]) == 0
    e = entries(prefix)
    assert set(e) == {"g1", "g2", "tr1.orf1"} and e["tr1.orf1"]["label"] == "metaT_ORF"


def test_legacy_edge_table_requires_new_projection(tmp_path, capsys):
    inputs = prepare_inputs(tmp_path, 600)
    write(tmp_path / "edge.tsv", "transcript\tgene_id\tcds_start_on_transcript\tcds_end_on_transcript\n"
                                 "tr1\tg1\t100\t399\n")
    assert cat.main(["prepare", *inputs, "--prefix", str(tmp_path / "p")]) == 1
    assert "Rerun metagt_extract.py" in capsys.readouterr().err


@pytest.mark.parametrize("length,start", [(240, 100), (600, 1)])  # too short, or starts after the projection
def test_non_candidate_is_kept_even_on_the_opposite_strand(tmp_path, length, start):
    prefix = str(tmp_path / "p")
    inputs = prepare_inputs(tmp_path, length, f"tr1\tg1\t{start}\t200\t-\n")
    assert cat.main(["prepare", *inputs, "--prefix", prefix]) == 0
    e = entries(prefix)
    assert set(e) == {"g1", "g2", "tr1.orf1"} and e["tr1.orf1"]["label"] == "metaT_ORF"


def test_prepare_without_orfs(tmp_path):
    cds = write(tmp_path / "cds.fna", ">g1 c1:1-6(+) covered=1.0000 partial=00 phase=0 transl_table=11\nATGTAA\n")
    prefix = str(tmp_path / "p")
    assert cat.main(["prepare", "--cds", cds, "--prefix", prefix]) == 0
    assert list(entries(prefix)) == ["g1"]


def test_finalize_prefers_cds_representative_and_translates(tmp_path):
    prefix = str(tmp_path / "p")
    assert cat.main(["prepare", *prepare_inputs(tmp_path, 240), "--prefix", prefix]) == 0
    # MMseqs2 picked the ORF as representative of a cluster that also holds g1; g2 is a singleton
    clusters = write(tmp_path / "cl.tsv", "tr1.orf1\ttr1.orf1\ntr1.orf1\tg1\ng2\tg2\n")
    cds_table = write(tmp_path / "cds.tsv", "gene_id\tcontig\tstart\tend\tstrand\ttranscripts\n"
                                            "g1\tc1\t1\t300\t+\ttr1,tr2\ng2\tc1\t401\t700\t-\ttr3\n")
    contigs = write(tmp_path / "contigs.tsv", "contig\tsample\toriginal_id\tlength\nc1\tmagA\tc1\t1000\n")
    out = str(tmp_path / "f")
    assert cat.main(["finalize", "--entries", prefix + ".entries.tsv", "--combined", prefix + ".combined.fna",
                     "--clusters", clusters, "--cds-table", cds_table, "--contigs", contigs, "--prefix", out]) == 0
    rows = open(out + ".catalogue.tsv").read().splitlines()
    cols = rows[0].split("\t")
    tab = {r.split("\t")[0]: dict(zip(cols, r.split("\t"))) for r in rows[1:]}
    assert set(tab) == {"g1", "g2"}  # the CDS represents the ORF's cluster
    assert tab["g1"]["members"] == "g1,tr1.orf1" and tab["g1"]["cluster_size"] == "2"
    assert tab["g1"]["contig_sample"] == "magA" and tab["g1"]["supporting_transcripts"] == "tr1,tr2"
    faa = dict(cat.read_fasta(out + ".catalogue.faa"))
    assert faa["g1"] == "M" * 99            # partial=10 on '+': no start, but ATG is M anyway
    assert faa["g2"] == "M" + "W" * 98       # genetic code 4 from the CDS header
    assert open(out + ".tx2gene.tsv").read().splitlines() == ["g1\tg1", "g2\tg2"]
    members = open(out + ".members.tsv").read().splitlines()
    assert "tr1.orf1\tg1" in members
    summary = open(out + ".catalogue_summary.tsv").read()
    assert "metaG_CDS\t2" in summary and "metaT_ORF\t0" in summary


def test_finalize_rejects_unknown_member(tmp_path, capsys):
    prefix = str(tmp_path / "p")
    assert cat.main(["prepare", *prepare_inputs(tmp_path, 240), "--prefix", prefix]) == 0
    clusters = write(tmp_path / "cl.tsv", "g1\tg1\ng1\tnot_a_candidate\n")
    assert cat.main(["finalize", "--entries", prefix + ".entries.tsv", "--combined", prefix + ".combined.fna",
                     "--clusters", clusters, "--prefix", str(tmp_path / "f")]) == 1
    assert "cluster member 'not_a_candidate' is not a catalogue candidate" in capsys.readouterr().err
