"""Failures of child processes must end the run with an error instead of hanging."""

import os
import signal
import subprocess
import sys
import time

import pytest

from merantk.align.engine import AlignError, kill_aligners, merge_streams, start_aligner
from merantk.core.procpool import WorkerLostError, describe_exit, ordered_map


def _square(x):
    return x * x


def _die(x):
    if x == 5:
        os.kill(os.getpid(), signal.SIGKILL)
    time.sleep(0.05)
    return x


def test_ordered_map_in_order():
    assert list(ordered_map(_square, iter(range(20)), 3)) == [i * i for i in range(20)]


def test_killed_worker_is_detected():
    with pytest.raises(WorkerLostError, match="memory"):
        list(ordered_map(_die, iter(range(50)), 3))


def test_describe_exit():
    assert "out-of-memory" in describe_exit(-9) and "out-of-memory" in describe_exit(137)
    assert "signal 15" in describe_exit(-15) and describe_exit(1) == "exit status 1"


def test_killed_aligner_stops_its_partner(tmp_path):
    # partner: endless output that nobody reads (blocks on the full pipe); the other one is killed
    py = sys.executable
    p1, s1 = start_aligner([py, "-c", "import sys\nwhile True: sys.stdout.write('x'*1000+'\\n')"], "A",
                           str(tmp_path / "a.log"))
    p2, _s2 = start_aligner([py, "-c", "import time; time.sleep(60)"], "B", str(tmp_path / "b.log"))
    time.sleep(0.5)
    p2.send_signal(signal.SIGKILL)
    t0 = time.time()
    while p1.poll() is None and time.time() - t0 < 10:
        time.sleep(0.1)
    assert p1.poll() is not None, "partner aligner still running"
    kill_aligners()
    assert merge_streams is not None and isinstance(s1.name, str) and AlignError and subprocess
