import pytest

from merantk.align import samrec as S
from merantk.core.cigar import clip_alignment, expand_md, format_md, mate_overlap, soft_clipped


def test_soft_clipped():
    assert soft_clipped("5S20M3S") == (5, 3)
    assert soft_clipped("2H5S20M") == (5, 0)
    assert soft_clipped("20M") == (0, 0)


@pytest.mark.parametrize("md", ["10", "3A6^AC15", "0A3^AC0T2", "5^G0C4"])
def test_md_roundtrip(md):
    assert format_md(expand_md(md)) == md


def test_clip_soft_with_indels():
    cig, pos, md, nm, seq, qual = clip_alignment("10M2D5M1I10M", 100, "3A6^AC15", "A" * 26, "I" * 26, 4, 3)
    assert cig == "4S6M2D5M1I7M3S"
    assert pos == 104
    assert md == "6^AC12"
    assert nm == 3  # 2 deleted + 1 inserted base
    assert len(seq) == 26


def test_clip_drops_border_deletion_and_skip():
    # clipping exactly up to a deletion/intron removes it and shifts the start
    cig, pos, md, nm, _, _ = clip_alignment("5M3N10M", 1, "15", "C" * 15, "I" * 15, 5, 0)
    assert cig == "5S10M" and pos == 1 + 5 + 3 and md == "10" and nm == 0
    cig, pos, md, nm, _, _ = clip_alignment("5M2D10M", 1, "5^AA10", "C" * 15, "I" * 15, 5, 0)
    assert cig == "5S10M" and pos == 8 and md == "10" and nm == 0


def test_clip_hard():
    cig, pos, md, nm, seq, qual = clip_alignment("2S20M", 100, "5T14", "ACGT" * 5 + "AC", "I" * 22, 6, 0,
                                                 hard=True)
    assert cig == "8H14M" and pos == 106 and md == "14" and nm == 0 and len(seq) == 14 == len(qual)


def test_mate_overlap():
    assert mate_overlap(100, 50, 130, 50) == 20
    assert mate_overlap(130, 50, 100, 50) == 20
    assert mate_overlap(100, 50, 100, 40) == 40
    assert mate_overlap(100, 20, 200, 20) == 0


def test_fix_overlap_pair():
    m1 = ["r", "99", "chr", "100", "60", "50M", "=", "130", "80", "A" * 50, "I" * 50, "NM:i:0", "MD:Z:50"]
    m2 = ["r", "147", "chr", "130", "60", "50M", "=", "100", "-80", "C" * 50, "I" * 50, "NM:i:1", "MD:Z:5T44"]
    assert S.fix_overlap(m1, m2, (0, 0), (0, 0), hard=False)
    # overlap 20: mate 1 loses 10 at the right, mate 2 10 at the left
    assert m1[5] == "40M10S" and m1[3] == "100"
    assert m2[5] == "10S40M" and m2[3] == "140"
    assert S.tags(m2)["MD"][1] == "40" and S.tags(m2)["NM"][1] == "0"
    assert m1[7] == "140" and m2[7] == "100"
