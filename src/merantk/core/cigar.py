"""CIGAR / MD / NM manipulation used to remove the overlap of read mates (``--fix-mate-overlap``).

These are clean re-implementations of softClipCigar/hardClipCigar/updateMDtag/updateNMtag of the
original aligner scripts. Clipping is done in reference (aligned base) coordinates: insertions that
fall into, or border, the clipped part are clipped as well, deletions/skips there are dropped and
the alignment start is shifted accordingly.
"""

from __future__ import annotations

import re

_CIG_RE = re.compile(r"(\d+)([MIDNSHP=X])")
_MD_RE = re.compile(r"(\d+)|(\^[A-Za-z]+)|([A-Za-z])")
REF_CONSUMING = set("MDN=X")
QUERY_CONSUMING = set("MIS=X")
ALN = set("M=X")


def parse_cigar(cigar: str) -> list[tuple[int, str]]:
    return [(int(n), op) for n, op in _CIG_RE.findall(cigar)]


def format_cigar(ops: list[tuple[int, str]]) -> str:
    # merge adjacent identical ops, drop zero length ops
    out: list[list] = []
    for n, op in ops:
        if n <= 0:
            continue
        if out and out[-1][1] == op:
            out[-1][0] += n
        else:
            out.append([n, op])
    return "".join(f"{n}{op}" for n, op in out)


def soft_clipped(cigar: str) -> tuple[int, int]:
    """Number of soft clipped bases at the left and right end."""
    ops = parse_cigar(cigar)
    left = right = 0
    i = 0
    while i < len(ops) and ops[i][1] in "HS":
        if ops[i][1] == "S":
            left += ops[i][0]
        i += 1
    j = len(ops) - 1
    while j > i and ops[j][1] in "HS":
        if ops[j][1] == "S":
            right += ops[j][0]
        j -= 1
    return left, right


def ref_span(cigar: str) -> int:
    return sum(n for n, op in parse_cigar(cigar) if op in REF_CONSUMING)


def _clip_left(ops: list[tuple[int, str]], n: int) -> tuple[list[tuple[int, str]], int, int, int]:
    """Remove ``n`` aligned bases from the left of the core ops (no S/H).
    Returns (new core ops, query bases removed, reference bases removed, MD items removed)."""
    q_removed = 0
    r_removed = 0
    md_removed = 0
    i = 0
    ops = list(ops)
    while i < len(ops) and n > 0:
        ln, op = ops[i]
        if op in ALN:
            take = min(ln, n)
            n -= take
            q_removed += take
            r_removed += take
            md_removed += take
            if take < ln:
                ops[i] = (ln - take, op)
                break
        elif op == "I":
            q_removed += ln
        elif op in "DN":
            r_removed += ln
            if op == "D":
                md_removed += ln
        i += 1
    ops = ops[i:]
    # never start an alignment with I/D/N
    while ops and ops[0][1] in "IDN":
        ln, op = ops.pop(0)
        if op == "I":
            q_removed += ln
        else:
            r_removed += ln
            if op == "D":
                md_removed += ln
    return ops, q_removed, r_removed, md_removed


def clip_alignment(cigar: str, pos: int, md: str | None, seq: str, qual: str, left: int, right: int,
                   hard: bool = False) -> tuple[str, int, str | None, int | None, str, str]:
    """Clip ``left``/``right`` aligned bases of an alignment.

    Returns (cigar, pos, md, nm, seq, qual) with the 1-based ``pos`` adjusted. NM is recomputed
    (mismatches + inserted + deleted bases) when an MD tag is available. With ``hard`` the clipped
    bases (and soft clipped bases on the same side) are removed from SEQ/QUAL.
    """
    ops = parse_cigar(cigar)
    lead: list[tuple[int, str]] = []
    trail: list[tuple[int, str]] = []
    while ops and ops[0][1] in "HS":
        lead.append(ops.pop(0))
    while ops and ops[-1][1] in "HS":
        trail.insert(0, ops.pop())
    md_items = expand_md(md) if md is not None else None
    cut_l = cut_r = 0

    if left > 0:
        ops, ql, rl, ml = _clip_left(ops, left)
        pos += rl
        if hard:
            cut_l = ql + sum(n for n, op in lead if op == "S")
        lead = _add_clip(lead, ql, hard)
        if md_items is not None:
            md_items = md_items[ml:]
    if right > 0:
        rops, qr, _, mr = _clip_left(list(reversed(ops)), right)
        ops = list(reversed(rops))
        if hard:
            cut_r = qr + sum(n for n, op in trail if op == "S")
        trail = list(reversed(_add_clip(list(reversed(trail)), qr, hard)))
        if md_items is not None and mr:
            md_items = md_items[:-mr]

    if hard and (cut_l or cut_r):
        end = len(seq) - cut_r
        seq = seq[cut_l:end]
        if qual != "*":
            qual = qual[cut_l:end]

    new_cigar = format_cigar(lead + ops + trail)
    new_md = nm = None
    if md_items is not None:
        new_md = format_md(md_items)
        ins = sum(n for n, op in ops if op == "I")
        nm = ins + sum(1 for it in md_items if it != "=")  # mismatches and deleted bases
    return new_cigar, pos, new_md, nm, seq, qual


def _add_clip(clipops: list[tuple[int, str]], n: int, hard: bool) -> list[tuple[int, str]]:
    """Add ``n`` clipped query bases to the clip operations adjacent to the alignment core.
    ``clipops`` is ordered from the read end towards the core."""
    if n <= 0:
        return clipops
    if hard:
        # S becomes H as the soft clipped bases are removed as well
        tot = sum(ln for ln, _ in clipops) + n
        return [(tot, "H")]
    hpart = [(ln, op) for ln, op in clipops if op == "H"]
    s = sum(ln for ln, op in clipops if op == "S") + n
    return hpart + [(s, "S")]


def expand_md(md: str) -> list[str]:
    """Expand an MD string into one item per reference base: '=' match, upper case base for a
    mismatch, lower case base for a deleted reference base."""
    items: list[str] = []
    for num, dele, mm in _MD_RE.findall(md):
        if num:
            items.extend("=" * int(num))
        elif dele:
            items.extend(dele[1:].lower())
        else:
            items.append(mm.upper())
    return items


def format_md(items: list[str]) -> str:
    out = []
    run = 0
    prev_del = False
    for it in items:
        if it == "=":
            run += 1
            prev_del = False
        elif it.islower():
            if not prev_del:
                out.append(str(run))
                out.append("^")
                run = 0
            out.append(it.upper())
            prev_del = True
        else:
            out.append(str(run))
            out.append(it)
            run = 0
            prev_del = False
    out.append(str(run))
    return "".join(out)


def mate_overlap(pos1: int, len1: int, pos2: int, len2: int) -> int:
    """Overlap of two mates given their start and aligned length (meRanX:getMateOverlap)."""
    if pos1 < pos2:
        o = pos1 + len1 - pos2
    elif pos1 > pos2:
        o = pos2 + len2 - pos1
    else:
        o = min(len1, len2)
    return o if o > 0 else 0
