"""Shared machinery of the bisulfite aligners.

Work flow (identical for all three aligners):

1. the FASTQ reads are filtered (optional Illumina QC / directionality checks) and bisulfite
   converted (forward reads C->T, reverse reads G->A) by one feeder process per aligner, which
   streams them through named pipes (no converted FASTQ files on disk). For bowtie2/HISAT2 the
   converted reads keep their original (core) name - these aligners seed their pseudo random
   generators with the read name, so this keeps results identical to the original tools. STAR
   gets running read numbers and its output is reordered in memory;
2. the aligner(s) are started and their SAM output is streamed back, grouped per read and merged
   with the original reads (which are read again from the input FASTQ files);
3. batches of reads are analysed - in parallel worker processes if requested - by a tool specific
   function that restores the original read sequence, filters alignments and decides between
   unique and multi mappers. Results are collected in input order, so output is deterministic;
4. the SAM files are assembled (only @SQ lines of hit references are kept), converted into sorted
   and indexed BAM files and optionally a bedGraph and m-bias plots are generated.
"""

from __future__ import annotations

import logging
import multiprocessing as mp
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import threading
from collections import Counter
from collections.abc import Callable, Iterable, Iterator
from dataclasses import dataclass, field
from typing import IO, Any

import numpy as np

from .. import __version__
from ..core.bam import SortedBamWriter, bedgraph
from ..core.io import ensure_dir, open_gzip_writer
from ..core.mbias import MBias
from ..core.procpool import describe_exit, ordered_map
from ..core.report import Report
from ..core.seq import (
    C2T_READ,
    G2A_READ,
    FqRec,
    c_fraction,
    classify_c_fraction,
    detect_qual_offset,
    directionality_ok,
    fastq_basename,
    illumina_passed,
    read_fastq,
)

log = logging.getLogger("merantk.align")

BATCH_SIZE = 20_000


class AlignError(Exception):
    pass


@dataclass
class AlignConfig:
    fastq_fwd: list[str] = field(default_factory=list)
    fastq_rev: list[str] = field(default_factory=list)
    out_dir: str = ""
    sam: str = ""
    threads: int = 1
    workers: int = 0  # analysis worker processes (0: automatic)
    first_n: int = -1
    qs_offset: int | None = None
    illumina_qc: bool = False
    force_dir: bool = False
    unmapped: bool = False
    unal_dir: str = ""
    save_mm: bool = False
    omit_bam: bool = False
    delete_sam: bool = False
    mbias_plot: bool = False
    mbias_qs: int = 30
    no_plots: bool = False
    fix_mate_overlap: bool = False
    hard_clip_mo: bool = False
    max_edit_dist: int = 2
    max_mm_rate: float = 0.05
    make_bg: bool = False
    min_bg_cov: int = 1
    bg_scale: str = ""
    dovetail: bool = False
    tmp_dir: str = ""
    report_ambiguous: bool = False
    command_line: str = ""
    strandedness: str = "auto"  # auto | forward | reverse (orientation of the -f / mate 1 reads)
    read_dir: str = "fr"  # set by apply_strandedness, recorded in the BAM header for meRanCall
    strand_note: str = ""  # how the strandedness was determined (for the summary)
    tool: str = "meRanT"

    @property
    def paired(self) -> bool:
        return bool(self.fastq_fwd) and bool(self.fastq_rev)

    @property
    def reverse_se(self) -> bool:
        return not self.fastq_fwd and bool(self.fastq_rev)


# --------------------------------------------------------------------------- reads


@dataclass(slots=True)
class ReadUnit:
    """One read (SE) or read pair (PE) handed to the analysers."""

    idx: int
    file_idx: int
    recs: tuple[FqRec, ...]

    def __reduce__(self):  # cheap pickling (units are sent to worker processes)
        return ReadUnit, (self.idx, self.file_idx, self.recs)


def _keep(cfg: AlignConfig, recs: tuple[FqRec, ...]) -> bool:
    if cfg.illumina_qc and not all(illumina_passed(r.head) for r in recs):
        return False
    if cfg.force_dir:
        if len(recs) == 2:
            return directionality_ok(recs[0].seq, False) and directionality_ok(recs[1].seq, True)
        return directionality_ok(recs[0].seq, cfg.reverse_se)
    return True


class ReadSource:
    """Iterates the (filtered) input reads, assigning running numbers."""

    def __init__(self, cfg: AlignConfig):
        self.cfg = cfg
        self.total = 0  # all reads seen (incl. filtered), per mate
        self.filtered_qc = 0
        self.filtered_dir = 0

    def __iter__(self) -> Iterator[ReadUnit]:
        cfg = self.cfg
        idx = 0
        self.total = self.filtered_qc = self.filtered_dir = 0
        if cfg.paired:
            for fi, (f1, f2) in enumerate(zip(cfg.fastq_fwd, cfg.fastq_rev, strict=True)):
                it2 = read_fastq(f2, cfg.first_n)
                for r1 in read_fastq(f1, cfg.first_n):
                    r2 = next(it2, None)
                    if r2 is None:
                        raise AlignError(f"{f1} and {f2} are not properly paired (different number of reads)")
                    if r1.bname() != r2.bname():
                        raise AlignError(f"{f1} and {f2} are not properly paired: {r1.name()} <> {r2.name()}")
                    self.total += 2
                    recs = (r1, r2)
                    if not self._accept(recs):
                        continue
                    yield ReadUnit(idx, fi, recs)
                    idx += 1
        else:
            files = cfg.fastq_fwd or cfg.fastq_rev
            for fi, f in enumerate(files):
                for r in read_fastq(f, cfg.first_n):
                    self.total += 1
                    recs = (r,)
                    if not self._accept(recs):
                        continue
                    yield ReadUnit(idx, fi, recs)
                    idx += 1

    def _accept(self, recs: tuple[FqRec, ...]) -> bool:
        cfg = self.cfg
        if cfg.illumina_qc and not all(illumina_passed(r.head) for r in recs):
            self.filtered_qc += len(recs)
            return False
        if cfg.force_dir and not _keep(cfg, recs):
            self.filtered_dir += len(recs)
            return False
        return True


FEED_BATCH = 4096  # reads per block handed to a FIFO writer thread
FEED_QUEUE = 64  # blocks queued per FIFO (must hold more than an aligner reads from one mate in a row)


def _conv_layout(cfg: AlignConfig) -> tuple[list[str], list[bytes]]:
    if cfg.paired:
        return ["fwd_reads_C2Tconv", "rev_reads_G2Aconv"], [C2T_READ, G2A_READ]
    if cfg.reverse_se:
        return ["rev_reads_G2Aconv"], [G2A_READ]
    return ["fwd_reads_C2Tconv"], [C2T_READ]


def _fifo_writer(path: str, q: Any, errors: list) -> None:
    try:
        with open(path, "wb", buffering=0) as fh:  # blocks until the aligner opens the FIFO
            try:
                import fcntl

                fcntl.fcntl(fh.fileno(), 1031, 1 << 20)  # F_SETPIPE_SZ: larger pipe buffer
            except OSError:
                pass
            while True:
                b = q.get()
                if b is None:
                    return
                fh.write(b)
    except OSError as e:  # aligner gone (broken pipe): keep draining so the producer never blocks
        errors.append(e)
        while q.get() is not None:
            pass


def _feed(cfg: AlignConfig, fifos: list[str], tables: list[bytes], names: str) -> None:
    """Child process: filter and bisulfite convert the reads and stream them into the FIFOs of
    one aligner (one writer thread per mate, so the aligner may read the mates in any order)."""
    import queue

    errors: list = []
    qs = [queue.Queue(maxsize=FEED_QUEUE) for _ in fifos]
    ths = [threading.Thread(target=_fifo_writer, args=(p, q, errors), daemon=True) for p, q in zip(fifos, qs,
                                                                                                    strict=True)]
    for t in ths:
        t.start()
    bufs: list[list[bytes]] = [[] for _ in fifos]
    suffix = (b"/1", b"/2")
    n = 0
    try:
        for u in ReadSource(cfg):
            nm = b"@%d" % u.idx if names == "index" else b"@" + u.recs[0].bname()
            for k, rec in enumerate(u.recs):
                tag = nm + suffix[k] if names == "suffix" else nm
                bufs[k].append(b"%s\n%s\n+\n%s\n" % (tag, rec.seq.translate(tables[k]), rec.qual))
            n += 1
            if n == FEED_BATCH:
                if errors:
                    break
                for q, b in zip(qs, bufs, strict=True):
                    q.put(b"".join(b))
                    b.clear()
                n = 0
        for q, b in zip(qs, bufs, strict=True):
            if b:
                q.put(b"".join(b))
    except Exception as e:  # noqa: BLE001 - reported through the exit code
        errors.append(e)
        sys.stderr.write(f"read conversion failed: {e}\n")
    finally:
        for q in qs:
            q.put(None)
        for t in ths:
            t.join()
        sys.stderr.flush()
        os._exit(1 if errors else 0)


class ReadFeeder:
    """Streams the converted reads to an aligner through named pipes (FIFOs), so no converted
    FASTQ file is written and conversion runs concurrently with the alignment.

    Every aligner gets its own feeder process: when the output of one aligner is not read for a
    while (the results of the other one are awaited), it stops reading its input, which must not
    stall the input of the other aligner. ``names``: 'plain' (original read name), 'suffix'
    (original name + /1, /2: aligners seed their random generators with the read name, this keeps
    results identical to the Perl meRanGh) or 'index' (running read number, for aligners whose
    output is reordered by read number)."""

    def __init__(self, cfg: AlignConfig, tmpdir: str, label: str, names: str = "plain"):
        base, tables = _conv_layout(cfg)
        self.paths = [os.path.join(tmpdir, f"{b}_{label}.fastq") for b in base]
        for p in self.paths:
            os.mkfifo(p)
        self.label = label
        self.proc = mp.get_context("fork").Process(target=_feed, args=(cfg, self.paths, tables, names),
                                                   daemon=True)
        self.proc.start()

    def finish(self) -> None:
        self.proc.join()
        if self.proc.exitcode != 0:
            raise AlignError(f"Read conversion for {self.label} failed (exit code {self.proc.exitcode})")

    def kill(self) -> None:
        if self.proc.is_alive():
            self.proc.kill()
            self.proc.join()


def log_read_filters(cfg: AlignConfig, src: Any, units: int) -> None:
    if src.filtered_dir:
        log.info("Skipped %d reads due to unassured directionality", src.filtered_dir)
    if cfg.illumina_qc:
        log.info("Filtered %d reads not passing Illumina QC", src.filtered_qc)
    if units == 0:
        raise AlignError("No reads to map: all filtered!")


def _read_batches(cfg: AlignConfig, names: bool, q: Any) -> None:
    """Child process of :class:`BatchReader`."""
    try:
        src = ReadSource(cfg)
        nm = 2 if cfg.paired else 1
        idx0 = 0
        texts: list[list[bytes]] = [[] for _ in range(nm)]
        fis: list[tuple[int, int]] = []
        nlist: list[bytes] = []
        last_fi = -1
        n = 0
        for u in src:
            for k, r in enumerate(u.recs):
                texts[k].append(r.text())
            if u.file_idx != last_fi:
                fis.append((n, u.file_idx))
                last_fi = u.file_idx
            if names:
                nlist.append(u.recs[0].bname())
            n += 1
            if n == BATCH_SIZE:
                q.put(("batch", (idx0, n, fis, nlist if names else None, [b"".join(t) for t in texts])))
                idx0 += n
                n = 0
                texts = [[] for _ in range(nm)]
                fis, nlist, last_fi = [], [], -1
        if n:
            q.put(("batch", (idx0, n, fis, nlist if names else None, [b"".join(t) for t in texts])))
        q.put(("done", src.total, src.filtered_qc, src.filtered_dir))
    except Exception as e:  # noqa: BLE001 - re-raised in the main process
        q.put(("error", f"{type(e).__name__}: {e}"))


class BatchReader:
    """Reads and filters the input reads (exactly like :class:`ReadSource`) in a separate process
    and hands them out in batches of FASTQ text: the main process never parses FASTQ records, it
    only attaches the alignments to the batches; the workers parse the reads.

    ``names``: also send the read names (needed to match the output of aligners that keep the
    original read names). After iterating, ``total``, ``filtered_qc`` and ``filtered_dir`` hold
    the same counts as :class:`ReadSource`."""

    def __init__(self, cfg: AlignConfig, names: bool = True):
        self.cfg = cfg
        self.names = names
        self.total = self.filtered_qc = self.filtered_dir = 0
        self.proc: Any = None

    def __iter__(self) -> Iterator[tuple]:
        ctx = mp.get_context("fork")
        q = ctx.Queue(maxsize=8)
        self.proc = ctx.Process(target=_read_batches, args=(self.cfg, self.names, q), daemon=True)
        self.proc.start()
        try:
            while True:
                msg = q.get()
                if msg[0] == "batch":
                    yield msg[1]
                elif msg[0] == "done":
                    self.total, self.filtered_qc, self.filtered_dir = msg[1:]
                    break
                else:
                    raise AlignError(f"Reading the input reads failed: {msg[1]}")
            self.proc.join()
        finally:
            self.kill()

    def kill(self) -> None:
        if self.proc is not None and self.proc.is_alive():
            self.proc.kill()
            self.proc.join()


def batch_units(b: tuple) -> list[ReadUnit]:
    """The reads of a :class:`BatchReader` batch as :class:`ReadUnit` objects."""
    idx0, n, fis, _names, texts = b
    mates = []
    for t in texts:
        it = iter(t.split(b"\n"))  # trailing empty string after the last newline is ignored
        mates.append([FqRec(h, s, p, q) for h, s, p, q in zip(it, it, it, it, strict=False)])
    fi = [0] * n
    for j, (off, f) in enumerate(fis):
        end = fis[j + 1][0] if j + 1 < len(fis) else n
        fi[off:end] = [f] * (end - off)
    return [ReadUnit(idx0 + i, fi[i], tuple(m[i] for m in mates)) for i in range(n)]


# --------------------------------------------------------------------------- aligner output


class SamStream:
    """Reads an aligner's SAM output (bytes), collects the header and groups the records by read
    name. Records stay raw lines: they are split in the worker processes, not in the main one.

    Reading starts lazily (on first access), so that several aligners can be started before any
    of them is waited for. With ``by_index`` the read names are running read numbers and the
    groups are put back into input order (the aligner may write them in any order)."""

    def __init__(self, fh: IO[bytes], name: str, proc: subprocess.Popen | None = None, by_index: bool = False):
        self.fh = fh
        self.name = name
        self.proc = proc
        self.by_index = by_index
        self._header: list[str] | None = None
        self._next: bytes | None = None

    def _read_header(self) -> None:
        if self._header is not None:
            return
        self._header = []
        for line in self.fh:
            if line.startswith(b"@"):
                self._header.append(line.decode())
                continue
            self._next = line
            break

    @property
    def header(self) -> list[str]:
        self._read_header()
        assert self._header is not None
        return self._header

    def _gen(self) -> Iterator[tuple[bytes, list[bytes]]]:
        cur = self._next
        if cur is not None:
            key = cur[:cur.find(b"\t")]
            if key.endswith((b"/1", b"/2")):
                key = key[:-2]
            grp = [cur]
            for line in self.fh:
                q = line[:line.find(b"\t")]
                if q == key or q[:-2] == key and q.endswith((b"/1", b"/2")):
                    grp.append(line)
                else:
                    yield key, grp
                    grp = [line]
                    key = q[:-2] if q.endswith((b"/1", b"/2")) else q
            yield key, grp
        if self.proc is not None and self.proc.wait() != 0:  # fail early, not after all reads
            raise AlignError(f"{self.name} failed, {describe_exit(self.proc.returncode)}"
                             f"{_log_tail(self.proc)}")

    def _reorder(self) -> Iterator[tuple[int, list[bytes]]]:
        pending: dict[int, list[bytes]] = {}
        nxt = 0
        for key, grp in self._gen():
            i = int(key)
            if i == nxt:
                yield i, grp
                nxt += 1
                while nxt in pending:
                    yield nxt, pending.pop(nxt)
                    nxt += 1
            elif i > nxt:  # the window is bounded by the aligner's threads x chunk size
                pending[i] = grp
            else:
                log.warning("Unexpected alignment of read %d in %s output", i, self.name)
        for i in sorted(pending):
            yield i, pending[i]

    def groups(self) -> Iterator[tuple[Any, list[bytes]]]:
        self._read_header()
        return self._reorder() if self.by_index else self._gen()


def merge_streams(batches: Iterable[tuple], streams: list[SamStream]) -> Iterator[tuple[tuple, list[list]]]:
    """Attach to every read of the :class:`BatchReader` batches the list of its (raw) alignment
    records from each stream. Aligners keep the input order (--reorder) or their output is
    reordered by read number (``by_index``); reads missing in the output get no records.
    Yields (batch, [records of read i in stream k for k in streams] for i in batch)."""
    its = [s.groups() for s in streams]
    heads: list[tuple[Any, list] | None] = [next(it, None) for it in its]
    by_index = [s.by_index for s in streams]
    empty: list = []
    for b in batches:
        idx0, n, _fis, names, _texts = b
        pers = []
        for i in range(n):
            per = []
            for k, it in enumerate(its):
                h = heads[k]
                if h is not None and h[0] == (idx0 + i if by_index[k] else names[i]):
                    per.append(h[1])
                    heads[k] = next(it, None)
                else:
                    per.append(empty)
            pers.append(per)
        yield b, pers
    for k, it in enumerate(its):
        h = heads[k]
        n = 0
        while h is not None:
            if n < 5:
                log.warning("Orphan alignment in %s output: %s", streams[k].name, h[0])
            n += 1
            h = next(it, None)
        if n:
            log.warning("%d orphan alignment groups in %s output", n, streams[k].name)


def _log_tail(proc: subprocess.Popen, n: int = 20) -> str:
    try:
        with open(proc._merantk_log) as fh:  # type: ignore[attr-defined]
            lines = fh.read().splitlines()[-n:]
    except OSError:
        return ""
    return ":\n" + "\n".join(lines) if lines else ""


_ALIGNERS: list[subprocess.Popen] = []


def kill_aligners() -> None:
    """Kill all aligner processes that are still running (after an error)."""
    for p in _ALIGNERS:
        if p.poll() is None:
            p.kill()
    _ALIGNERS.clear()


def _watch_aligner(proc: subprocess.Popen, name: str) -> None:
    """Detector for aligners that die: a killed aligner (typically by the out-of-memory killer of the
    batch system) would otherwise leave its partner blocked on a full pipe and the whole run hanging.
    The other aligners are killed at once, so that their output streams end and the run fails."""
    rc = proc.wait()
    if rc == 0:
        return
    log.error("%s died: %s%s", name, describe_exit(rc), _log_tail(proc))
    for p in list(_ALIGNERS):
        if p is not proc and p.poll() is None:
            p.kill()


def start_aligner(cmd: list[str], name: str, log_path: str, by_index: bool = False) -> tuple[subprocess.Popen,
                                                                                               SamStream]:
    log.info("Running %s: %s", name, " ".join(shlex.quote(c) for c in cmd))
    errfh = open(log_path, "w")
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=errfh, bufsize=1 << 20)
    proc._merantk_err = errfh  # type: ignore[attr-defined]
    proc._merantk_log = log_path  # type: ignore[attr-defined]
    _ALIGNERS.append(proc)
    threading.Thread(target=_watch_aligner, args=(proc, name), daemon=True).start()
    assert proc.stdout is not None
    return proc, SamStream(proc.stdout, name, proc, by_index)


def finish_aligner(proc: subprocess.Popen, name: str) -> None:
    rc = proc.wait()
    proc._merantk_err.close()  # type: ignore[attr-defined]
    with open(proc._merantk_log) as fh:  # type: ignore[attr-defined]
        txt = fh.read()
    if txt.strip():
        sys.stderr.write(txt)
    if rc != 0:
        raise AlignError(f"{name} failed, {describe_exit(rc)}")


# --------------------------------------------------------------------------- batch analysis


@dataclass
class BatchResult:
    sam_u: list[str] = field(default_factory=list)
    sam_m: list[str] = field(default_factory=list)
    amb: list[str] = field(default_factory=list)
    unal: list[tuple[int, int, bytes]] = field(default_factory=list)  # (file idx, mate, fastq record)
    stats: Counter = field(default_factory=Counter)
    mapped_u: set[str] = field(default_factory=set)
    mapped_m: set[str] = field(default_factory=set)
    mbias: MBias | None = None


_WORKER: dict[str, Any] = {}


def _init_worker(analyser: Callable, cfg: Any) -> None:
    _WORKER["fn"] = analyser
    _WORKER["cfg"] = cfg


def _analyse(analyser: Callable, item: tuple, cfg: Any) -> BatchResult:
    """Parse the reads, split the raw alignment records, run the analyser and compact its result
    (one string per output instead of one per record: much cheaper to send back to the main
    process)."""
    b, pers = item
    units = batch_units(b)
    dec = [(u, [[ln.decode().rstrip("\n").split("\t") for ln in g] for g in per])
           for u, per in zip(units, pers, strict=True)]
    r = analyser(dec, cfg)
    for name in ("sam_u", "sam_m", "amb"):
        v = getattr(r, name)
        if len(v) > 1:
            setattr(r, name, ["".join(v)])
    if len(r.unal) > 1:
        by: dict[tuple[int, int], list[bytes]] = {}
        for fi, mate, txt in r.unal:
            by.setdefault((fi, mate), []).append(txt)
        r.unal = [(fi, mate, b"".join(v)) for (fi, mate), v in by.items()]
    return r


def _run_batch(item: tuple) -> BatchResult:
    return _analyse(_WORKER["fn"], item, _WORKER["cfg"])


def run_batches(items: Iterable[tuple], analyser: Callable, cfg: Any, workers: int) -> Iterator[BatchResult]:
    """Analyse the (batch, alignment records) items of :func:`merge_streams`, in input order."""
    if workers <= 1:
        for it in items:
            yield _analyse(analyser, it, cfg)
        return
    yield from ordered_map(_run_batch, items, workers, _init_worker, (analyser, cfg))


# --------------------------------------------------------------------------- metrics

_CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def unit_outcome(st: Counter, unique: bool, genome: str, spliced: bool, both: bool | None = None) -> None:
    """Count the outcome of one read (pair) that has at least one alignment after filtering
    (genome aligners): unique / multi mapper, RNA strand, spliced, both mates or one mate."""
    if not unique:
        st["u_multi"] += 1
        return
    st["u_unique"] += 1
    st["u_plus" if genome == "C2T" else "u_minus"] += 1
    if spliced:
        st["u_spliced"] += 1
    if both is not None:
        st["u_pair_both" if both else "u_pair_single"] += 1


NM_HIST = 10  # histogram of NM (mismatches + indels) per unique record; last bin: >= NM_HIST


def record_metrics(st: Counter, f: list[str]) -> None:
    """Accumulate base level metrics of one unique alignment record."""
    m = sc = ins = dl = 0
    for n, op in _CIGAR_RE.findall(f[5]):
        if op in "M=X":
            m += int(n)
        elif op == "S":
            sc += int(n)
        elif op == "I":
            ins += int(n)
        elif op == "D":
            dl += int(n)
    st["m_records"] += 1
    st["m_aligned"] += m
    st["m_softclip"] += sc
    st["m_ins"] += ins
    st["m_del"] += dl
    st["m_query"] += m + sc + ins
    for t in f[11:]:
        if t.startswith("NM:i:"):
            nm = int(t[5:])
            st["m_nm"] += nm
            st[f"h_nm{min(nm, NM_HIST)}"] += 1
            break


def report_inputs(r: Report, cfg: AlignConfig, src: Any, units: int) -> None:
    """Common input section; ``units``: reads (single-end) or read pairs submitted."""
    paired = cfg.paired
    unit = "read pairs" if paired else "reads"
    n_in = src.total // 2 if paired else src.total
    r.section("Input")
    for f in cfg.fastq_fwd + cfg.fastq_rev:
        r.add("FASTQ file", f)
    r.add(f"{unit} in input", n_in)
    if cfg.illumina_qc:
        r.add("filtered: Illumina QC flag", src.filtered_qc // (2 if paired else 1), n_in, 1)
    if cfg.force_dir:
        r.add("filtered: not bisulfite converted as expected", src.filtered_dir // (2 if paired else 1), n_in, 1)
    r.add(f"{unit} aligned", units, n_in)
    lib = "paired-end" if paired else "single-end"
    note = f" ({cfg.strand_note})" if cfg.strand_note else ""
    r.add("library", f"{lib}, {cfg.strandedness} stranded{note}")
    if paired and cfg.strandedness == "reverse":
        r.add("forward (C->T) reads", "mate 2 (RNA strand)")


def report_bases(r: Report, st: Counter) -> None:
    if not st["m_records"]:
        return
    r.section("Unique alignments (records)")
    r.add("alignment records", st["m_records"])
    r.add("aligned bases", st["m_aligned"])
    r.add("mismatch + indel rate (NM / aligned bases, %)", 100.0 * st["m_nm"] / max(1, st["m_aligned"]))
    r.add("soft clipped bases (% of read bases)", 100.0 * st["m_softclip"] / max(1, st["m_query"]))
    r.add("inserted bases", st["m_ins"])
    r.add("deleted bases", st["m_del"])
    if st["m_overlap_fixed"]:
        r.add("pairs with mate overlap clipped", st["m_overlap_fixed"])


def nm_hist(st: Counter) -> list[tuple[str, int]]:
    return [(str(k) if k < NM_HIST else f">={NM_HIST}", st[f"h_nm{k}"]) for k in range(NM_HIST + 1)]


def plot_alignment(cfg: AlignConfig, root: str, heading: str, unit: str, outcome: list[tuple[str, float, str]],
                   unique: list[tuple[str, float]], st: Counter) -> dict[str, str]:
    """``<root>_stats.png`` (outcome of the read (pairs), properties of the unique alignments,
    NM distribution) and ``<root>_hist.tsv``; ``outcome``: (label, count, colour),
    ``unique``: (label, % of unique)."""
    from ..core import plots as P

    res = {"hist_tsv": P.write_hist(root + "_hist.tsv", {
        "outcome": [(k, v) for k, v, _ in outcome], "unique": unique, "nm_per_alignment": nm_hist(st)})}
    if cfg.no_plots:
        return res
    plt = P.pyplot()
    if plt is None:
        return res
    fig, ax = P.figure(plt, [["out", "out"], ["uniq", "nm"]], heading, (10, 5.4), [1, 1.6])
    P.stacked_share(ax["out"], outcome, f"Outcome per {unit[:-1]}", f"{unit} aligned")
    P.hbars(ax["uniq"], unique, "Unique alignments", "% of uniquely aligned " + unit)
    h = nm_hist(st)
    tot = sum(v for _, v in h)
    a = ax["nm"]
    if tot:
        x = np.arange(len(h))
        a.bar(x, [100.0 * v / tot for _, v in h], width=0.7, color=P.SERIES[0])
        a.set_xticks(x, [k for k, _ in h])
        a.yaxis.set_major_formatter(lambda y, _: f"{y:.0f}%")
        a.grid(axis="x", visible=False)
        a.set_xlabel("mismatches + indels (NM), bisulfite conversions excluded", fontsize=8, color=P.INK2)
        P.title(a, "Mismatches per unique alignment record", f"% of {P.fmt_n(tot)} records")
    else:
        P.empty(a, "no unique alignments")
    res["plot"] = P.save(fig, root + "_stats.png")
    return res


# --------------------------------------------------------------------------- output


class OutputCollector:
    """Writes batch results in input order and keeps global statistics.

    Alignments are streamed straight into coordinate sorted, indexed BAM files; no SAM file is
    written."""

    def __init__(self, cfg: AlignConfig, outs: dict[str, Any], header: list[str], tmp_dir: str):
        self.cfg = cfg
        hdr = [h for h in header if not h.startswith("@CO")] + [pg_line(cfg), co_line(cfg)]
        threads = max(1, cfg.threads // 2)
        self.bam_u = SortedBamWriter(outs["bam"], hdr, threads, tmp_dir)
        self.bam_m = SortedBamWriter(outs["mm"], hdr, threads, tmp_dir) if outs["mm"] else self.bam_u
        self.amb = open(outs["amb"], "w") if outs["amb"] else None
        self.unal_paths: list[list[str]] = outs["unal"]
        self.unal_fh: dict[tuple[int, int], Any] = {}
        self.stats: Counter = Counter()
        self.mapped_u: set[str] = set()
        self.mapped_m: set[str] = set()
        self.mbias = MBias(cfg.mbias_qs, cfg.qs_offset or 33) if cfg.mbias_plot else None

    def _unal(self, file_idx: int, mate: int) -> Any:
        key = (file_idx, mate)
        fh = self.unal_fh.get(key)
        if fh is None:
            path = self.unal_paths[mate][file_idx]
            if path.endswith((".gz", ".gzip")):
                fh = open_gzip_writer(path)
            else:
                fh = open(path, "wb", buffering=1 << 20)
            self.unal_fh[key] = fh
        return fh

    def add(self, r: BatchResult) -> None:
        self.bam_u.write(r.sam_u)
        self.bam_m.write(r.sam_m)
        if self.amb is not None and r.amb:
            self.amb.write("".join(r.amb))
        if self.cfg.unmapped:
            for fi, mate, txt in r.unal:
                self._unal(fi, mate).write(txt)
        self.stats.update(r.stats)
        self.mapped_u |= r.mapped_u
        self.mapped_m |= r.mapped_m
        if self.mbias is not None and r.mbias is not None:
            self.mbias.merge(r.mbias)

    def close(self) -> dict[str, str]:
        res = {"bam": self.bam_u.close()}
        if self.bam_m is not self.bam_u:
            res["bam_mm"] = self.bam_m.close()
        if self.amb is not None:
            self.amb.close()
        for fh in self.unal_fh.values():
            fh.close()
        # create (possibly empty) unmapped read files for all inputs
        if self.cfg.unmapped:
            for mate, paths in enumerate(self.unal_paths):
                for fi, _ in enumerate(paths):
                    if (fi, mate) not in self.unal_fh:
                        self._unal(fi, mate).close()
        return res


def pg_line(cfg: AlignConfig) -> str:
    return f"@PG\tID:{cfg.tool}\tPN:{cfg.tool}\tVN:{__version__}\tCL:\"{cfg.command_line}\"\n"


def co_line(cfg: AlignConfig) -> str:
    """BAM header comment telling meRanCall how the reads relate to the RNA strand."""
    lib = "paired" if cfg.paired else "single"
    return f"@CO\tmeRanTK:read_dir={cfg.read_dir}\tstrandedness={cfg.strandedness}\tlibrary={lib}\n"


def resolve_outputs(cfg: AlignConfig) -> dict[str, Any]:
    """Determine output file names. ``--sam`` only gives the base name (a .sam/.bam suffix is
    removed): alignments go to ``<name>_sorted.bam`` (and ``<name>_multimappers_sorted.bam``)."""
    if cfg.omit_bam:
        log.warning("--no-bam/-ob is ignored: meRanTK 2 writes sorted, indexed BAM files only")
    if cfg.delete_sam:
        log.warning("--delete-sam/-ds is ignored: meRanTK 2 does not write SAM files")
    name = cfg.sam or cfg.tool
    for suf in (".sam", ".bam"):
        if name.endswith(suf):
            name = name[: -len(suf)]
    if cfg.out_dir:
        name = os.path.join(cfg.out_dir, os.path.basename(name))
    out_dir = os.path.dirname(name) or "."
    ensure_dir(out_dir)
    root = name
    res: dict[str, Any] = {"root": root, "out_dir": out_dir, "bam": root + "_sorted.bam"}
    res["mm"] = root + "_multimappers_sorted.bam" if cfg.save_mm else None
    unal_dir = cfg.unal_dir or out_dir
    if cfg.unal_dir:
        ensure_dir(unal_dir)
    res["amb"] = os.path.join(unal_dir, os.path.basename(root) + "_ambiguos.txt") if cfg.report_ambiguous \
        else None
    files = [cfg.fastq_fwd, cfg.fastq_rev] if cfg.paired else [cfg.fastq_fwd or cfg.fastq_rev]
    res["unal"] = [[os.path.join(unal_dir, "%s_unmapped%s" % fastq_basename(f)) for f in fl] for fl in files]
    res["mbias"] = [root + "_m-bias_fwd.png", root + "_m-bias_rev.png"]
    return res


def default_workers(cfg: AlignConfig) -> int:
    if cfg.workers > 0:
        return cfg.workers
    return 1 if cfg.threads < 4 else max(1, cfg.threads // 4)


def make_tmpdir(cfg: AlignConfig, out_dir: str) -> str:
    base = cfg.tmp_dir or out_dir
    ensure_dir(base)
    return tempfile.mkdtemp(prefix=f"{cfg.tool}_tmp_", dir=base)


def finalize(cfg: AlignConfig, outs: dict[str, Any], collector: OutputCollector) -> dict[str, str]:
    """Close the BAM files, create m-bias plots and the bedGraph."""
    res = collector.close()
    if collector.mbias is not None:
        m = collector.mbias
        mates = (0, 1) if cfg.paired else ((1,) if cfg.reverse_se else (0,))
        for mate in mates:
            label = "forward" if mate == 0 else "reverse"
            png = outs["mbias"][mate]
            if m.plot(png, mate, label):
                m.write_table(png[:-4] + ".txt", mate)
                print("\nm-bias plot generation completed.")
    if cfg.make_bg:
        bg = outs["root"] + ".bg"
        log.info("Creating bedGraph %s", bg)
        res["bg"] = bedgraph(res["bam"], bg, cfg.min_bg_cov, cfg.bg_scale)
    return res


def check_tool(cmd: str, name: str) -> str:
    path = shutil.which(cmd)
    if path is None:
        raise AlignError(f"{name} executable '{cmd}' not found (install it or put it on PATH)")
    return path


def pump_stderr(proc: subprocess.Popen) -> threading.Thread:  # pragma: no cover - utility
    def run() -> None:
        assert proc.stderr is not None
        for line in proc.stderr:
            sys.stderr.write(line)

    t = threading.Thread(target=run, daemon=True)
    t.start()
    return t


def apply_strandedness(cfg: AlignConfig) -> str:
    """Make sure the sense (RNA strand) reads are treated as forward reads.

    ``cfg.strandedness`` describes the reads given first (``-f``, or ``-r`` when only ``-r`` is
    given): ``forward`` - they are from the RNA strand (e.g. directional / "FR" protocols),
    ``reverse`` - they are from the complementary strand (e.g. dUTP / TruSeq stranded, "RF"),
    ``auto`` - decided from the base composition: after bisulfite conversion sense reads have
    almost no C, antisense reads almost no G.

    Paired-end reverse libraries: mate 2 is used as forward (C->T converted) read and mate 1 as
    reverse (G->A converted) read. Single-end reverse libraries: the reads are aligned as reverse
    reads (G->A). The reads are not modified, so read ends and qualities stay as sequenced.
    Returns the read orientation for meRanCall (``fr``, or ``rf`` for antisense single-end reads)."""
    paired = cfg.paired
    first = cfg.fastq_fwd or cfg.fastq_rev
    given_rev = not cfg.fastq_fwd  # legacy: reads given with -r only
    mode = (cfg.strandedness or "auto").lower()
    if mode not in ("auto", "forward", "reverse"):
        raise AlignError(f"--strandedness must be auto, forward or reverse, got {cfg.strandedness}")
    if mode == "auto":
        frac, n = c_fraction(first)
        kind = classify_c_fraction(frac)
        what = "mate 1 reads" if paired else "reads"
        if kind is None:
            raise AlignError(
                f"Cannot infer the library strandedness: C/(C+G) of the {what} is {frac:.3f} (expected < "
                f"0.3 for forward or > 0.7 for reverse stranded bisulfite libraries). Unstranded or not "
                f"bisulfite converted data? Use --strandedness forward|reverse to override.")
        antisense = kind == "antisense"
        msg = (f"Library strandedness inferred from {n} {what}: C/(C+G) = {frac:.3f} -> "
               f"{'reverse' if antisense else 'forward'} stranded")
        if paired:
            frac2, _ = c_fraction(cfg.fastq_rev)
            msg += f" (mate 2: C/(C+G) = {frac2:.3f})"
            kind2 = classify_c_fraction(frac2)
            if kind2 is None or kind2 == kind:
                log.warning("mate 2 reads do not look like the complementary strand of mate 1 "
                            "(C/(C+G) = %.3f); check the input files", frac2)
        print(msg)
        cfg.strand_note = f"inferred, C/(C+G) of {what} {frac:.3f}"
        if not paired and given_rev and not antisense:
            log.warning("reads given with -r look forward stranded: aligning them as forward reads "
                        "(use --strandedness reverse to force the old behaviour)")
    else:
        antisense = mode == "reverse"
        cfg.strand_note = "given"
    if paired:
        if antisense:
            print("Reverse stranded library: mate 2 reads are aligned as forward (C->T) reads, "
                  "mate 1 reads as reverse (G->A) reads")
            cfg.fastq_fwd, cfg.fastq_rev = cfg.fastq_rev, cfg.fastq_fwd
        read_dir = "fr"
    else:
        cfg.fastq_fwd, cfg.fastq_rev = ([], list(first)) if antisense else (list(first), [])
        read_dir = "rf" if antisense else "fr"
    cfg.strandedness = "reverse" if antisense else "forward"
    cfg.read_dir = read_dir
    return read_dir


def qual_offset(cfg: AlignConfig) -> int:
    if cfg.qs_offset:
        return cfg.qs_offset
    files = cfg.fastq_fwd or cfg.fastq_rev
    print("No quality score offset specified, trying to determine from fastq file....")
    q = detect_qual_offset(files[0])
    if q == 0:
        raise AlignError("Could not determine quality score offset.")
    print(f"Your fastq files seem to have a quality score offset of {q} ... using this value")
    return q
