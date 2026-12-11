"""e4e_per_node.py -- per-node reproduction of the safeguarded E4/E4d search (E4e).

Post-review follow-up (NOT pre-registered; review item R4 / question 5 of the
2026-12-11 simulated AIJ review, REVIEW_pearl_aij_sim.md).

The E4 (d=16) and E4d (d=24) b=2 safeguarded searches are re-run on the SAME
trees -- identical seeds csvlog.seed(4600000, 4, b[, depth], eps, p, rep),
rep = 0..63 (the E4/E4d rep range), v2 BLAKE2b order stream -- with per-node
instrumentation: for
every examined internal node,

  * its role (E/C/A) at entry, from its value and the search window,
  * whether the order used at the node was best-first (b=2: the two children
    examined in value order), and
  * the number of leaves read in its subtree (the node's reproduction).

One CSV row per tree into data/data_E4e_alpha-beta-exponent-function.csv.

The instrumented search mirrors searchlib.gametree.alphabeta exactly (same
recursion, same cut rule, same single fn(k,j) call per node).  Because the
order draws are a deterministic function of (tree_seed, k, j) and the search
is deterministic given (tree, order), the per-tree leaf counts must equal the
canonical data_E4 / data_E4d rows exactly; the --check flag verifies that
against the canonical CSVs and fails the run otherwise.

Usage:
    python3 e4e_per_node.py                     # full grid (1920 trees)
    python3 e4e_per_node.py --quick             # smoke test (18 trees)
    python3 e4e_per_node.py --procs 24
    python3 e4e_per_node.py --data-dir SCRATCH  # write the CSV elsewhere
"""
from __future__ import annotations

import argparse
import os
import sys
import time

# Single-threaded BLAS per worker (see run_experiments.py for the rationale:
# the 2026-12-05 futex-stall on the shared 64-core host).
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

import math  # noqa: E402

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "common"))
sys.path.insert(0, HERE)
import searchlib as sl  # noqa: E402
import ordering  # noqa: E402

BASE_SEED = 4600000
B = 2
E4E_EPS = [0.0, 0.25, 0.5, 0.75, 1.0]   # E4 grid minus eps = 0.1
E4E_P = [0.0, 0.5, 1.0]                  # the three regimes: advice better
E4E_TREES = 64                           # than / equal to / worse than random
# (reps 0..63, the E4/E4d rep range)
E4E_DEPTHS = [16, 24]                    # (p=0), uniform law (p=0.5), worst (p=1)
QUICK = dict(eps=[0.0, 0.5, 1.0], p=[0.0, 0.5, 1.0], trees=2, depths=[16])

HEADER = ["b", "depth", "eps", "p", "rep", "seed", "leaves", "exp", "nodes",
          "n_bf", "l_bf", "n_nb", "l_nb",
          "n_bfE", "l_bfE", "n_bfC", "l_bfC", "n_bfA", "l_bfA",
          "n_nbE", "l_nbE", "n_nbC", "l_nbC", "n_nbA", "l_nbA"]
# roles: E exact, C cut, A all  (order of the two index slots: [g][r],
# g = 0 best-first / 1 not-best-first, r = 0 E / 1 C / 2 A)


def _seed(depth: int, eps: float, p: float, rep: int) -> int:
    # E4 (d=16) seeds carry no depth; E4d (d=24) seeds carry the depth.
    if depth == E4E_DEPTHS[0]:
        return sl.csvlog.seed(BASE_SEED, 4, B, eps, p, rep)
    return sl.csvlog.seed(BASE_SEED, 4, B, depth, eps, p, rep)


def _instrumented(tree, fn, levels, b: int, d: int):
    """Mirror of searchlib.gametree.alphabeta with per-node statistics.

    Returns (root_value, leaves, nodes, n, l) where n, l are the (2, 3)
    per-(order-group x role) node counts and subtree-leaf sums.
    """
    leaves_arr = tree.leaves
    count = 0
    n = np.zeros((2, 3), dtype=np.int64)
    l = np.zeros((2, 3), dtype=np.float64)
    ntot = 0

    def rec(k: int, j: int, alpha: float, beta: float) -> float:
        nonlocal count, ntot
        if k == d:
            count += 1
            return float(leaves_arr[j])
        kids = fn(k, j)
        v = levels[k][j]
        if k % 2 == 0:  # MAX: C if V >= beta, A if V <= alpha, else E
            if v >= beta:
                r = 1
            elif v <= alpha:
                r = 2
            else:
                r = 0
            # best-first at MAX: the larger child first
            v0, v1 = levels[k + 1][j * b], levels[k + 1][j * b + 1]
            g = 0 if ((v0 >= v1) == (kids[0] == 0)) else 1
        else:  # MIN: C if V <= alpha, A if V >= beta, else E
            if v <= alpha:
                r = 1
            elif v >= beta:
                r = 2
            else:
                r = 0
            v0, v1 = levels[k + 1][j * b], levels[k + 1][j * b + 1]
            g = 0 if ((v0 <= v1) == (kids[0] == 0)) else 1
        c0 = count
        if k % 2 == 0:  # MAX
            val = -math.inf
            for i in kids:
                val = max(val, rec(k + 1, j * b + int(i), alpha, beta))
                alpha = max(alpha, val)
                if alpha >= beta:
                    break
        else:  # MIN
            val = math.inf
            for i in kids:
                val = min(val, rec(k + 1, j * b + int(i), alpha, beta))
                beta = min(beta, val)
                if beta <= alpha:
                    break
        nl = count - c0
        n[g, r] += 1
        l[g, r] += nl
        ntot += 1
        return val

    val = rec(0, 0, -math.inf, math.inf)
    return val, count, ntot, n, l


def _worker(task):
    depth, eps, p, rep = task
    seed = _seed(depth, eps, p, rep)
    rng = np.random.default_rng(seed)
    tree = sl.gametree.iid_leaves(B, depth, rng, dist="uniform")
    levels = sl.gametree.level_values(tree)
    fn = ordering.mixed_order_fn(tree, eps, p, seed)
    _, count, ntot, n, l = _instrumented(tree, fn, levels, B, depth)
    row = [B, depth, eps, p, rep, seed, count,
           math.exp(math.log(float(count)) / depth), ntot]
    row += [int(n[0].sum()), float(l[0].sum()), int(n[1].sum()), float(l[1].sum())]
    for g in (0, 1):
        for r in (0, 1, 2):
            row += [int(n[g, r]), float(l[g, r])]
    return row


def _canonical(path: str) -> dict:
    if not os.path.exists(path):
        return {}
    rows = {}
    with open(path) as fh:
        next(fh)
        for line in fh:
            parts = line.strip().split(",")
            eps, p, rep, seed, leaves = (float(parts[2]), float(parts[3]),
                                         int(parts[4]), int(parts[5]), int(parts[6]))
            rows[(eps, p, rep, seed)] = leaves
    return rows


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--procs", type=int, default=8)
    ap.add_argument("--data-dir", default=os.path.join(HERE, "..", "data"))
    ap.add_argument("--no-check", action="store_true",
                    help="skip the exact match against the canonical E4/E4d CSVs")
    args = ap.parse_args()

    eps = QUICK["eps"] if args.quick else E4E_EPS
    pset = QUICK["p"] if args.quick else E4E_P
    trees = QUICK["trees"] if args.quick else E4E_TREES
    depths = QUICK["depths"] if args.quick else E4E_DEPTHS
    tasks = [(depth, e, p, rep) for depth in depths for e in eps
             for p in pset for rep in range(trees)]
    print(f"[e4e] tasks={len(tasks)} procs={args.procs} "
          f"depths={depths} eps={eps} p={pset} trees={trees}", flush=True)

    from multiprocessing import Pool
    out_dir = os.path.abspath(args.data_dir)
    os.makedirs(out_dir, exist_ok=True)
    out = os.path.join(out_dir, "data_E4e_alpha-beta-exponent-function.csv")
    rows = []
    t0 = time.time()
    with Pool(args.procs) as pool:
        for i, row in enumerate(pool.imap_unordered(_worker, tasks), 1):
            rows.append(row)
            if i % 128 == 0 or i == len(tasks):
                sl.csvlog.write_csv(out, HEADER, rows)
                print(f"[e4e] {i}/{len(tasks)} done, {time.time() - t0:.0f}s",
                      flush=True)

    rows.sort(key=lambda r: (r[1], r[3], r[2], r[4]))
    sl.csvlog.write_csv(out, HEADER, rows)

    if not args.no_check:
        bad = 0
        checked = 0
        canon = {}
        for depth in depths:
            name = ("data_E4_alpha-beta-exponent-function.csv" if depth == 16
                    else "data_E4d_alpha-beta-exponent-function.csv")
            canon.update(_canonical(os.path.join(out_dir, name)))
        for row in rows:
            key = (row[2], row[3], row[4], row[5])
            if key in canon:
                checked += 1
                if canon[key] != row[6]:
                    bad += 1
                    print(f"[e4e][CHECK FAIL] {key}: instrumented={row[6]} "
                          f"canonical={canon[key]}", flush=True)
        print(f"[e4e] canonical check: {checked} trees compared, {bad} mismatches",
              flush=True)
        if checked == 0:
            print("[e4e] WARNING: no canonical CSVs found; check skipped", flush=True)
        elif bad:
            sys.exit(1)
    print(f"[e4e] wrote {out}", flush=True)


if __name__ == "__main__":
    main()
