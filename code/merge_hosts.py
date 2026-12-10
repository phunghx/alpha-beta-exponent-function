"""merge_hosts.py -- merge the two hosts' E1/E2 CSVs into the canonical files.

The E1 and E2 grids were split across the shared servers (data/hosts.json):
host-02 ran e1b2 + e2b23 (pulled back as data/e1_host02.csv and
data/e2_host02.csv); host-01 ran e1b3 + e2b4 (its data_E1/...csv and
data_E2/...csv pulled back into --host01-dir, default data/host01/).  In the
v2 rerun (2026-12-08) e2b4 ran on host-02 as well, so e2_host02.csv then holds
every E2 row and host-01 contributes only data_E1 (e1b3); the host-01 E2 file
is read only if it exists.  The completeness check below is unchanged.

The server-side checkpoint CSVs also contain rows from the pytest smoke grid
(depth 4, 3 reps -- see the 2026-12-05 host-01 relaunch), and the local data/
directory holds quick-run files from Mac development.  This script keeps
exactly the pre-registered grid and nothing else:

  * every row's (task-id) must be a grid point (junk rows are dropped);
  * no grid point may be missing or duplicated in the merge;
  * every row's seed must equal csvlog.seed(BASE_SEED, exp, *params);
  * rows are written back in grid order, byte format matching csvlog.write_csv
    (csv.writer, CRLF), atomically (tmp + rename).

Usage:
    python3 merge_hosts.py [--data DIR] [--host01-dir DIR]
"""
from __future__ import annotations

import argparse
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "common"))
sys.path.insert(0, HERE)
import searchlib as sl  # noqa: E402
import run_experiments as rx  # noqa: E402

E1_HDR = ["b", "depth", "model", "sigma", "rep", "seed", "leaves", "exp"]
E2_HDR = ["b", "model", "theta", "depth", "rep", "seed", "leaves", "exp"]


def _read_rows(path, hdr, idcols, want, rows, src_label, depth_check=None):
    """Read one source CSV into `rows` (id -> raw row strings).

    `want` maps task-id tuple -> task tuple; rows outside it are smoke-grid
    junk and are dropped (counted, reported).  `depth_check` is (col, value):
    a row whose depth column differs is junk too -- needed for E2, whose
    task id (b, theta, rep) excludes depth, so the quick grid's depth-4 rows
    share ids with the real depth-14 grid.  Duplicate ids and seed
    mismatches are fatal.
    """
    junk = 0
    with open(path, newline="") as fh:
        for i, row in enumerate(csv.reader(fh)):
            if i == 0:
                assert row == hdr, f"{path}: bad header {row}"
                continue
            if not row:
                continue
            if depth_check is not None and row[depth_check[0]] != depth_check[1]:
                junk += 1
                continue
            rid = tuple(row[c] for c in idcols)
            if rid not in want:
                junk += 1
                continue
            assert rid not in rows, f"{src_label}: duplicate id {rid}"
            task = want[rid]  # (exp, *params): csvlog.seed(BASE_SEED, *task)
            exp_seed = sl.csvlog.seed(rx.BASE_SEED, *task)
            got_seed = int(row[5])
            assert got_seed == exp_seed, (
                f"{src_label}: seed mismatch at {rid}: {got_seed} != {exp_seed}")
            rows[rid] = row
    return junk


def _write_atomic(path, hdr, ordered_rows):
    buf_rows = [hdr] + list(ordered_rows)
    tmp = path + ".tmp"
    with open(tmp, "w", newline="") as fh:
        w = csv.writer(fh)
        for r in buf_rows:
            w.writerow(list(r))
    os.replace(tmp, path)


def merge_e1(data_dir, h01_dir):
    # task tuple (b, d, m, s, r): seed parts = (1, b, d, m, s, r)
    tasks = [t for b in (2, 3) for t in rx._e1_tasks(b, False)]
    want = {tuple(str(x) for x in t): (1, *t) for t in tasks}
    rows = {}
    j1 = _read_rows(os.path.join(data_dir, "e1_host02.csv"), E1_HDR,
                    (0, 1, 2, 3, 4), want, rows, "e1_host02")
    j2 = _read_rows(os.path.join(h01_dir, "data_E1_alpha-beta-exponent-function.csv"),
                    E1_HDR, (0, 1, 2, 3, 4), want, rows, "host01-e1b3")
    missing = [t for t in tasks if tuple(str(x) for x in t) not in rows]
    assert not missing, f"E1: {len(missing)} grid points missing, e.g. {missing[:3]}"
    out = os.path.join(data_dir, "data_E1_alpha-beta-exponent-function.csv")
    _write_atomic(out, E1_HDR, [rows[tuple(str(x) for x in t)] for t in tasks])
    print(f"E1: wrote {len(rows)} rows to {out} "
          f"(host02 junk dropped: {j1}, host01 junk dropped: {j2})")


def merge_e2(data_dir, h01_dir):
    # task tuple (b, theta, rep, depth): seed parts = (2, b, theta, rep)
    tasks = [t for b in (2, 3, 4) for t in rx._e2_tasks(b, False)]
    want = {tuple(str(x) for x in (t[0], t[1], t[2])): (2, t[0], t[1], t[2])
            for t in tasks}
    rows = {}
    dc = (3, str(rx.E2_DEPTH))  # depth column; the quick grid's depth-4 rows share ids
    j1 = _read_rows(os.path.join(data_dir, "e2_host02.csv"), E2_HDR,
                    (0, 2, 4), want, rows, "e2_host02", depth_check=dc)
    h01_e2 = os.path.join(h01_dir, "data_E2_alpha-beta-exponent-function.csv")
    if os.path.exists(h01_e2):
        j2 = _read_rows(h01_e2, E2_HDR, (0, 2, 4), want, rows, "host01-e2b4",
                        depth_check=dc)
    else:  # v2 rerun (2026-12-08): e2b4 ran on host-02, so e2_host02.csv has all b
        j2 = 0
        print("E2: no host-01 E2 file; every E2 row comes from e2_host02.csv")
    missing = [t for t in tasks
               if tuple(str(x) for x in (t[0], t[1], t[2])) not in rows]
    assert not missing, f"E2: {len(missing)} grid points missing, e.g. {missing[:3]}"
    out = os.path.join(data_dir, "data_E2_alpha-beta-exponent-function.csv")
    _write_atomic(out, E2_HDR,
                  [rows[tuple(str(x) for x in (t[0], t[1], t[2]))] for t in tasks])
    print(f"E2: wrote {len(rows)} rows to {out} "
          f"(host02 junk dropped: {j1}, host01 junk dropped: {j2})")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=os.path.join(HERE, "..", "data"))
    ap.add_argument("--host01-dir", default=None)
    a = ap.parse_args()
    data_dir = os.path.abspath(a.data)
    h01_dir = os.path.abspath(a.host01_dir or os.path.join(data_dir, "host01"))
    merge_e1(data_dir, h01_dir)
    merge_e2(data_dir, h01_dir)


if __name__ == "__main__":
    main()
