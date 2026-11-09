"""Light weight helpers for SAM records represented as lists of fields."""

from __future__ import annotations

from ..core.cigar import clip_alignment, mate_overlap, soft_clipped
from ..core.seq import revcomp


def tags(f: list[str]) -> dict[str, tuple[str, str]]:
    """Optional fields of a record as {TAG: (type, value)}."""
    d = {}
    for t in f[11:]:
        p = t.split(":", 2)
        if len(p) == 3:
            d[p[0]] = (p[1], p[2])
    return d


def tag_int(f: list[str], name: str, default: int | None = None) -> int | None:
    pre = name + ":"
    for t in f[11:]:
        if t.startswith(pre):
            return int(t.split(":", 2)[2])
    return default


def has_tag(f: list[str], name: str) -> bool:
    pre = name + ":"
    return any(t.startswith(pre) for t in f[11:])


def set_tag(f: list[str], name: str, typ: str, value) -> None:
    pre = name + ":"
    for i in range(11, len(f)):
        if f[i].startswith(pre):
            f[i] = f"{name}:{typ}:{value}"
            return
    f.append(f"{name}:{typ}:{value}")


def remove_tag(f: list[str], name: str) -> None:
    pre = name + ":"
    f[11:] = [t for t in f[11:] if not t.startswith(pre)]


def restore_seq(f: list[str], orig: str) -> None:
    """Replace the (converted) read sequence by the original one."""
    f[9] = revcomp(orig) if int(f[1]) & 0x10 else orig


def unpair(f: list[str]) -> None:
    """Turn a mate whose partner was filtered out into a single read record."""
    flag = int(f[1])
    if flag & 0x1:
        flag &= ~0x2
        flag |= 0x8
        flag &= ~0x20
    f[1] = str(flag)
    f[6] = "*"
    f[7] = "0"
    f[8] = "0"


def mapped_length(f: list[str], clips: tuple[int, int]) -> int:
    return len(f[9]) - clips[0] - clips[1]


def to_line(f: list[str]) -> str:
    return "\t".join(f) + "\n"


def fix_overlap(m1: list[str], m2: list[str], clips1: tuple[int, int], clips2: tuple[int, int],
                hard: bool) -> bool:
    """Remove the overlapping part of two mates: the left-most mate is clipped at its right end by
    ceil(o/2) bases, the right-most mate at its left end by floor(o/2) bases. MD/NM are updated."""
    o = mate_overlap(int(m1[3]), mapped_length(m1, clips1), int(m2[3]), mapped_length(m2, clips2))
    if o <= 0:
        return False
    trim_l = o // 2
    trim_r = o - trim_l
    for f in (m1, m2):
        fwd = not (int(f[1]) & 0x10)
        left, right = (0, trim_r) if fwd else (trim_l, 0)
        if left == 0 and right == 0:
            continue
        t = tags(f)
        md = t["MD"][1] if "MD" in t else None
        cig, pos, md2, nm, seq, qual = clip_alignment(f[5], int(f[3]), md, f[9], f[10], left, right, hard)
        f[5], f[3], f[9], f[10] = cig, str(pos), seq, qual
        if md2 is not None:
            set_tag(f, "MD", "Z", md2)
            set_tag(f, "NM", "i", nm)
    m1[7] = m2[3]
    m2[7] = m1[3]
    return True


def clips_of(f: list[str], local: bool = True) -> tuple[int, int]:
    return soft_clipped(f[5]) if local else (0, 0)


def mbias_clips(f: list[str], clips: tuple[int, int]) -> tuple[int, int]:
    """Clips in original read orientation."""
    return (clips[1], clips[0]) if int(f[1]) & 0x10 else clips


def end_clips(cigar: str) -> tuple[int, int]:
    """Soft + hard clipped bases at both ends (for m-bias accounting after mate overlap clipping)."""
    from ..core.cigar import parse_cigar

    ops = parse_cigar(cigar)
    left = right = 0
    for n, op in ops:
        if op in "SH":
            left += n
        else:
            break
    for n, op in reversed(ops):
        if op in "SH":
            right += n
        else:
            break
    return left, right


def soft_clipped_f(f: list[str]) -> tuple[int, int]:
    return soft_clipped(f[5])
