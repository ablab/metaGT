"""Tests for bin/metagt_merge_counts.py with fake salmon output directories."""
import json

from conftest import load_bin

mc = load_bin("metagt_merge_counts")


def salmon_dir(tmp_path, name, rows, meta=None, lib=None):
    d = tmp_path / name
    (d / "aux_info").mkdir(parents=True)
    (d / "quant.sf").write_text("Name\tLength\tEffectiveLength\tTPM\tNumReads\n" +
                                "".join("%s\t900\t700\t%s\t%s\n" % r for r in rows))
    (d / "aux_info" / "meta_info.json").write_text(json.dumps(meta or {}))
    if lib is not None:
        (d / "lib_format_counts.json").write_text(json.dumps(lib))
    return str(d)


def test_merge_orders_rows_and_columns_and_fills_zeros(tmp_path):
    cat = tmp_path / "cat.tsv"
    cat.write_text("entry\tlabel\ng2\tmetaG_CDS\ng1\tmetaG_CDS\ntr.orf1\tmetaT_ORF\n")
    s2 = salmon_dir(tmp_path, "s2", [("g1", "10.0", "5.5"), ("g2", "0.0", "0")],
                    meta={"num_processed": 100, "num_mapped": 60, "percent_mapped": 60.0, "library_types": ["ISR"]},
                    lib={"expected_format": "ISR", "strand_mapping_bias": 0.02,
                         "num_frags_with_inconsistent_or_orphan_mappings": 4})
    s1 = salmon_dir(tmp_path, "s1", [("g2", "3.0", "1.25")])
    prefix = str(tmp_path / "out")
    assert mc.main(["--catalogue", str(cat), "--prefix", prefix, "S2=" + s2, "S1=" + s1]) == 0
    assert open(prefix + ".counts.tsv").read().splitlines() == [
        "entry\tS1\tS2", "g2\t1.250\t0.000", "g1\t0.000\t5.500", "tr.orf1\t0.000\t0.000"]
    assert open(prefix + ".tpm.tsv").read().splitlines()[2] == "g1\t0.0000\t10.0000"
    summary = open(prefix + ".quant_summary.tsv").read().splitlines()
    assert summary[2] == "S2\t100\t60\t60.00\tISR\tISR\t0.020\t4\t1"


def test_merge_rejects_unknown_entries_and_duplicate_samples(tmp_path, capsys):
    cat = tmp_path / "cat.tsv"
    cat.write_text("entry\tlabel\ng1\tmetaG_CDS\n")
    s1 = salmon_dir(tmp_path, "s1", [("other", "1", "1")])
    assert mc.main(["--catalogue", str(cat), "--prefix", str(tmp_path / "o"), "S1=" + s1]) == 1
    assert "entries not in the catalogue" in capsys.readouterr().err
    s2 = salmon_dir(tmp_path, "s2", [("g1", "1", "1")])
    assert mc.main(["--catalogue", str(cat), "--prefix", str(tmp_path / "o"), "S=" + s2, "S=" + s2]) == 1
