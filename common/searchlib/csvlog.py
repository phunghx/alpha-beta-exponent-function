"""Seeds, CSV output and environment capture.

Seeds are derived from the parameters of a run, never drawn: the same grid point
always gets the same seed, on any machine, in any order, under any process count.
"""
from __future__ import annotations

import csv
import os
import platform
import subprocess
import sys
import zlib
from typing import Iterable, Sequence


def seed(base: int, *parts) -> int:
    """A reproducible seed for one grid point.

    `base` is the project's BASE_SEED (100000 * project number); `parts` are the
    experiment number and the parameters of the point.  Formatting floats through
    repr keeps 0.5 and 0.50 identical, and the result fits in 31 bits.
    """
    key = "|".join(repr(p) for p in parts).encode()
    return (base + zlib.crc32(key)) % (2 ** 31)


def write_csv(path: str, header: Sequence[str], rows: Iterable[Sequence]) -> str:
    """Write one experiment's rows.  Every row must carry its seed."""
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        for r in rows:
            w.writerow(list(r))
    return path


def read_csv(path: str) -> list:
    with open(path) as fh:
        return list(csv.DictReader(fh))


def write_env(path: str, extra: str = "") -> str:
    """Record the environment a run happened in, for the project's passport."""
    try:
        import numpy
        npv = numpy.__version__
    except ImportError:
        npv = "absent"
    try:
        commit = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True,
                                text=True, cwd=os.path.dirname(os.path.abspath(path)),
                                timeout=10).stdout.strip() or "unknown"
    except (OSError, subprocess.SubprocessError):
        commit = "unknown"
    try:
        from . import __version__ as slv
    except ImportError:
        slv = "unknown"
    lines = [
        f"python {sys.version.split()[0]}",
        f"numpy {npv}",
        f"platform {platform.platform()}",
        f"searchlib {slv}",
        f"git commit {commit}",
    ]
    if extra:
        lines.append(extra)
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return path
