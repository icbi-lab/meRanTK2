import os

import pytest


def _rc(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def test_struct_calibrate(tmp_path):
    pytest.importorskip("RNA")
    from conftest import write_fasta

    from merantk.util.struct_calibrate import auc, calibrate, write

    assert auc([1, 2, 3], [0, 0]) == 1.0 and auc([0, 0], [1, 2]) == 0.0 and auc([1], [1]) == 0.5
    # persistent sites: Cs in stable GC hairpins; dependent sites: Cs in poly-A
    a = "A" * 70
    hairpin = a + "GGGCGCGGAC" + "GAAA" + _rc("GGGCGCGGAC") + a
    single = a + "C" + a
    seq = hairpin * 6 + single * 6
    write_fasta(str(tmp_path / "g.fa"), {"chr1": seq})
    rows = ["#SeqID\trefPos\trefStrand\tmethRate.KO\tmethRate.WT\tsignificant"]
    for k in range(6):
        rows.append(f"chr1\t{k * len(hairpin) + 70 + 4}\t+\t0.5\t0.5\t0")  # persistent, in the stem
        rows.append(f"chr1\t{6 * len(hairpin) + k * len(single) + 71}\t+\t0.0\t0.6\t1")  # dependent
    rows.append("chr1\t5\t+\t0.0\t0.0\t0")  # unmethylated: no class
    d = tmp_path / "diff.tsv"
    d.write_text("\n".join(rows) + "\n")
    res = calibrate(str(d), "KO", str(tmp_path / "g.fa"), [37.0, 60.0], w=60, span=60)
    assert res["wt"] == "WT" and res["n_dependent"] == 6 and res["n_persistent"] == 6
    for r in res["temps"].values():
        assert r["auc"] == 1.0
        th, fd, fp = r["youden"]
        assert fd == 0.0 and fp == 1.0
    files = write(str(tmp_path / "c"), res)
    assert os.path.getsize(files["plot"]) > 0
    assert len(open(files["thresholds"]).read().splitlines()) == 1 + 2 * 19
    with pytest.raises(ValueError, match="groups"):
        calibrate(str(d), "N2", str(tmp_path / "g.fa"), [60.0])
