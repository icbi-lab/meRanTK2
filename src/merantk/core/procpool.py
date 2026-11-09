"""Process pool that fails instead of hanging when a worker is killed.

``multiprocessing.Pool`` silently replaces a worker that died (for example killed by the kernel or
the batch system because the job ran out of memory) and waits forever for the result of the task
the worker was running. ``ProcessPoolExecutor`` detects the loss and raises ``BrokenProcessPool``,
which is turned here into an error that names the likely cause."""

from __future__ import annotations

import multiprocessing as mp
from collections import deque
from collections.abc import Callable, Iterable, Iterator
from concurrent.futures import ProcessPoolExecutor
from concurrent.futures.process import BrokenProcessPool
from typing import Any


class WorkerLostError(RuntimeError):
    """A worker process died without reporting a result."""


def describe_exit(rc: int | None) -> str:
    """Human readable exit status of a child process (negative: killed by a signal)."""
    if rc is None:
        return "still running"
    sig = -rc if rc < 0 else (rc - 128 if rc > 128 else 0)
    if sig == 9:
        return (f"exit status {rc}: killed by SIGKILL, most likely because the job exceeded its memory limit "
                "(out-of-memory kill); give the job more memory or use fewer threads/workers")
    if sig:
        return f"exit status {rc}: killed by signal {sig}"
    return f"exit status {rc}"


def ordered_map(fn: Callable[[Any], Any], items: Iterable[Any], workers: int, initializer: Callable | None = None,
                initargs: tuple = (), window: int | None = None) -> Iterator[Any]:
    """Apply ``fn`` to ``items`` in ``workers`` forked processes and yield the results in input order.

    At most ``window`` (default 2 * workers) items are in flight, so a lazy input is not consumed
    ahead of the workers. Raises :class:`WorkerLostError` when a worker dies."""
    window = window or 2 * workers
    ex = ProcessPoolExecutor(workers, mp_context=mp.get_context("fork"), initializer=initializer, initargs=initargs)
    pending: deque = deque()
    try:
        try:
            for it in items:
                pending.append(ex.submit(fn, it))
                if len(pending) > window:
                    yield pending.popleft().result()
            while pending:
                yield pending.popleft().result()
        except BrokenProcessPool as e:
            raise WorkerLostError("a worker process died while analysing the data (" + describe_exit(-9)
                                  + "; see the job log of the scheduler)") from e
    finally:
        ex.shutdown(wait=False, cancel_futures=True)
