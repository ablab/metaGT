"""Tests for bin/metagt_catalogue.py (prepare / finalize; MMseqs2 clusters are written by hand)."""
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


def prepare_inputs(tmp_path, orf_len):
    cds = write(tmp_path / "cds.fna",
                ">g1 c1:1-300(+) covered=0.9000 partial=10 phase=0 transl_table=11\n" + "ATG" * 99 + "TAA\n"
                ">g2 c1:401-700(-) covered=1.0000 partial=00 phase=0 transl_table=4\n" + "ATG" + "TGA" * 98 + "TAA\n")
    orf_seq = "ATG" * (orf_len // 3 - 1) + "TAA"
    orf = write(tmp_path / "td.cds", ">tr1.p1 GENE.tr1~~tr1.p1  ORF type:complete (+),score=1 len:9 tr1:11-%d(+)\n%s\n"
                % (10 + orf_len, orf_seq))
    pep = write(tmp_path / "td.pep", ">tr1.p1 x\n%s*\n" % ("M" * (orf_len // 3 - 1)))
    edge = write(tmp_path / "edge.tsv", "transcript\tgene_id\tcds_start_on_transcript\tcds_end_on_transcript\n"
                                         "tr1\tg1\t100\t399\n")
    return ["--cds", cds, "--orf-cds", orf, "--orf-pep", pep, "--edge", edge]


def entries(prefix):
    rows = open(prefix + ".entries.tsv").read().splitlines()
    cols = rows[0].split("\t")
    return {r.split("\t")[0]: dict(zip(cols, r.split("\t"))) for r in rows[1:]}


def test_prepare_edge_orf_replaces_truncated_cds(tmp_path):
    prefix = str(tmp_path / "p")
    assert cat.main(["prepare", *prepare_inputs(tmp_path, 600), "--prefix", prefix]) == 0
    e = entries(prefix)
    assert set(e) == {"g2", "tr1.orf1"}  # g1 replaced
    assert e["tr1.orf1"]["label"] == "metaT_ORF_extends_metaG" and e["tr1.orf1"]["replaces"] == "g1"
    assert e["g2"]["strand"] == "-" and e["g2"]["transl_table"] == "4"


def test_prepare_shorter_orf_does_not_replace(tmp_path):
    prefix = str(tmp_path / "p")
    assert cat.main(["prepare", *prepare_inputs(tmp_path, 240), "--prefix", prefix]) == 0  # ORF [11,250] misses 100-399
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
