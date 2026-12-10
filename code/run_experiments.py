"""run_experiments.py -- generate all numerical data for the paper
(the alpha-beta exponent as a function of move-ordering quality).

Writes one CSV per experiment into ../data as data_E<N>_alpha-beta-exponent-function.csv.
Pure NumPy, CPU only, fixed parameter-derived seeds; every row records the seed
it used.  Runs on Python 3.10 and numpy 1.26/2.x (no version-specific APIs).

Leaf model: iid U[0,1) leaves (searchlib default, Pearl's model; the STAGE1
discussion names "iid-continuous uniform trees").

Grids (BRIEF section 4; see RESULTS.md for the as-run design):
  E1  b=2 depths 8..20 (step 2), b=3 depths 8..18 (step 2; d=20 at b=3 would
      need ~70 GB of level arrays and was dropped -- deviation, RESULTS.md);
      models perfect, random, absolute/scale noise at sigma in {0.02,0.10,0.50,2.00};
      100 trees per point (brief's probe used 20 and was too noisy; the s.e. of
      the per-depth means must be < 0.01, verified in make_figdata.py).
  E2  Mallows-theta grid {0, 0.25, 0.5, 1, 2, 4, 8, 32} (stated grid: 0 = uniform
      endpoint, 32 = large-theta/perfect endpoint; standard parameterisation
      exp(-theta*d), see ordering.py), b=2,3,4, depth 14, 100 trees.
  E3  std of level values vs height above the leaves, b=2 (d=16), b=3 (d=14),
      b=4 (d=12), 32 trees.
  E4  safeguarded mixing: b=2, d=16, eps x p grid, 64 trees.
  E1x exploratory follow-up (2026-12-06, NOT part of the pre-registered grid,
      reported as such in RESULTS.md): b=2 depths 22, 24, 26 -- beyond E1's
      d=20 limit -- with absolute/scale noise at sigma=0.02 and the random
      baseline, 100 trees per point.  Tests whether the E1 crossover between
      the absolute and scale series completes at larger depth, as E3's
      geometric spread-decay rate (0.8075 per ply at b=2) predicts.

Usage:
    python3 run_experiments.py                     # full run, all keys
    python3 run_experiments.py --only e1b2,e3      # a subset (host split)
    python3 run_experiments.py --quick             # tiny grids, smoke test
    python3 run_experiments.py --procs 24          # process pool size
    python3 run_experiments.py --timeone           # time the two heaviest trees
    python3 run_experiments.py --write-env host-01 # record the run environment
    python3 run_experiments.py --data-dir SCRATCH  # write CSVs elsewhere (tests)

Full runs are checkpointed: the CSV is rewritten (atomically) every
FLUSH_EVERY completed tasks, and a rerun of the same key skips every grid
point already in the CSV (keyed on the task-id columns in RUN_META).  A
watchdog thread kills the run if a pool worker dies or if no task completes
for STALL_SECS -- two deadlock modes observed on the shared host, neither
visible to an "is the process alive" check (the Python 3.10 Pool waits
forever on a worker the OS killed after it took a task: the 2026-12-04
13-h hang; a futex-stuck pool with every process alive: the 2026-12-05
e2b4 freeze).  The loss on abort is at most the unflushed tasks; rerun to
resume.  BLAS runs single-threaded per worker (see the OPENBLAS_NUM_THREADS
note above the numpy import) to avoid the thread-pool deadlock.
"""
from __future__ import annotations

import argparse
import csv
import io
import os
import signal
import sys
import threading
import time
from multiprocessing import Pool

# Single-threaded BLAS per worker.  On the 64-core shared host the default
# OpenBLAS (one thread pool per process, sized to the core count) left the
# 2026-12-05 e2b4 run with all 24 workers stuck in futex_wait while the host
# sat ~75% idle -- a thread-pool/allocator deadlock, not a CPU shortage.  The
# tasks are memory-bound vector ops, so BLAS threading buys nothing here.
# Must be set before numpy is imported (OpenBLAS reads it at load time).
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
# No transparent huge pages for numpy arrays.  numpy madvise()s every large
# allocation for huge pages; on a host whose RAM is mostly page cache (THP
# defrag = "madvise") each such fault runs direct reclaim and compaction.
# On 2026-12-08 the host-01 e1b3 workers spent ~93% of their time in the
# kernel this way (b3 d18 tasks took > 7 min instead of ~1 min); with this
# setting the same tasks run at user speed.  Memory placement only: the
# numbers computed are unchanged.  Read by numpy at import time.
os.environ.setdefault("NUMPY_MADVISE_HUGEPAGE", "0")

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "common"))
sys.path.insert(0, HERE)
import searchlib as sl  # noqa: E402
import ordering  # noqa: E402

DATA = os.path.join(HERE, "..", "data")
BASE_SEED = 4600000  # 100000 * project number; disjoint from the other papers
SLUG = "alpha-beta-exponent-function"

# ------------------------------------------------------------- grid constants

E1_TREES = 100          # brief: probe's 20 trees were too noisy; s.e. < 0.01 required
E1_SIGMAS = [0.02, 0.10, 0.50, 2.00]
E1_MODELS = ["perfect", "random", "absolute", "scale"]
E1_DEPTHS = {2: [8, 10, 12, 14, 16, 18, 20],
             3: [8, 10, 12, 14, 16, 18]}  # b=3 d=20 dropped: ~70 GB per worker

E2_TREES = 100
E2_DEPTH = 14
E2_THETAS = [0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 32.0]  # stated grid (see module docstring)

E3_TREES = 32
E3_DEPTHS = {2: 16, 3: 14, 4: 12}

E4_TREES = 64
E4_DEPTH = 16
E4_EPS = [0.0, 0.1, 0.25, 0.5, 0.75, 1.0]
E4_P = [0.0, 0.25, 0.5, 0.75, 1.0]
# E4d: the reviewer question "does the P3 dip persist at larger depth?"
# Same safeguarded grid as E4 (b=2), extended to the two depths requested.
E4D_DEPTHS = [20, 24]
E5_BRANCH_FRAC = 0.6  # share of leaf variance carried by the branch offsets

# E1x: exploratory depth extension of E1 at b=2 (b=3 stops at d=18: ~70 GB
# per worker).  Three depths beyond E1's d=20 limit; the same three series
# that carry the E1 crossover story (absolute/scale at the pre-registered
# sigma=0.02, plus the random baseline needed for the finite-depth bias).
E1X_TREES = 100
E1X_B = 2
E1X_DEPTHS = [22, 24, 26]
E1X_SIGMA = 0.02

# Per-worker memory is dominated by the level arrays (sum_{k<=d} b^k floats,
# ~1.5 * b^d * 8 bytes: ~4.7 GB at b=3 d=18, ~3.6 GB at b=4 d=14) plus the
# leaf vector; the 2026-12-05 --timeone measurement puts the single-task
# peak at 7.4 GB.  The 2026-12-04 run with 24 e1b3 workers deadlocked after
# per-worker RSS grew to ~128 GB (glibc arenas keep freed numpy memory; see
# the MALLOC_ARENA_MAX=2 launch note), exhausting the shared host's RAM.
# The caps below stay under ~250 GB worst case so the host's other tenants
# and the OS keep their headroom.
PROCS_CAP = {"e1b2": 48, "e1b3": 16, "e2b23": 48, "e2b4": 24, "e3": 48, "e4": 48,
             "e1x": 24}  # e1x: only 9 tasks, b=2 d=26 level arrays ~1.6 GB/worker

FLUSH_EVERY = 25   # completed tasks between checkpoint rewrites
LOG_EVERY = 100    # completed tasks between progress lines

# Per key: (idcols, id_of) -- the CSV columns that identify a task, and the
# task tuple -> id tuple in the same order (stringified for the comparison).
# Checkpoints are keyed on these, so a rerun resumes where it stopped.
RUN_META = {
    "e1b2": ([0, 1, 2, 3, 4], lambda t: t),                    # b,depth,model,sigma,rep
    "e1b3": ([0, 1, 2, 3, 4], lambda t: t),
    "e2b23": ([0, 2, 4], lambda t: (t[0], t[1], t[2])),        # b,theta,rep
    "e2b4": ([0, 2, 4], lambda t: (t[0], t[1], t[2])),
    "e3": ([0, 1], lambda t: t),                               # b,rep
    "e4": ([0, 1, 2, 3, 4],
           lambda t: (t[0], E4_DEPTH, t[1], t[2], t[3])),      # b,depth,eps,p,rep
    "e1x": ([0, 1, 2, 3, 4], lambda t: t),                     # b,depth,model,sigma,rep
    "e4d": ([0, 1, 2, 3, 4], lambda t: t),                     # b,depth,eps,p,rep
    "e5": ([0, 1], lambda t: t),                               # b,rep
}


def log(msg: str):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def write_csv_exp(name: str, header, rows):
    sl.csvlog.write_csv(os.path.join(DATA, name), header, rows)
    log(f"wrote {name} ({len(rows)} rows)")


def _done_ids(path, idcols):
    """Task ids already in the checkpoint CSV (as raw CSV strings)."""
    done = set()
    if not os.path.exists(path):
        return done
    with open(path, newline="") as fh:
        for i, row in enumerate(csv.reader(fh)):
            if i == 0 or not row:
                continue
            done.add(tuple(row[c] for c in idcols))
    return done


def _checkpoint(path, header, new_rows):
    """Append new_rows to the checkpoint CSV atomically (tmp + rename),
    preserving all prior content byte-for-byte.  Formatting matches
    csvlog.write_csv exactly (csv.writer's excel dialect, CRLF endings)."""
    old = ""
    if os.path.exists(path):
        with open(path, newline="") as fh:
            old = fh.read()
        if old and not old.endswith("\n"):
            old += "\n"
    buf = io.StringIO(newline="")
    w = csv.writer(buf)
    if not old:
        w.writerow(header)
    for r in new_rows:
        w.writerow(list(r))
    tmp = path + ".tmp"
    with open(tmp, "w", newline="") as fh:
        fh.write(old + buf.getvalue())
    os.replace(tmp, path)


def _collect(procs, worker, tasks):
    if procs > 1:
        with Pool(procs, maxtasksperchild=8) as pool:
            results = pool.map(worker, tasks)
    else:
        results = [worker(t) for t in tasks]
    return [r for sub in results for r in sub]


def _run(key: str, tasks, worker, header, quick: bool, procs: int):
    procs = max(1, min(procs, PROCS_CAP.get(key, procs)))
    t0 = time.time()
    log(f"{key}: {len(tasks)} tasks, {procs} procs" + (" (quick)" if quick else ""))
    if quick:  # smoke test: legacy single-shot write, no resume
        rows = _collect(procs, worker, tasks)
        write_csv_exp(os.path.join(DATA, _csvname(key)), header, rows)
        log(f"{key}: done in {time.time() - t0:.1f}s")
        return

    # ---- full run: checkpointed, resumable ----
    idcols, id_of = RUN_META[key]
    path = os.path.join(DATA, _csvname(key))
    done = _done_ids(path, idcols)
    todo = [t for t in tasks if tuple(str(x) for x in id_of(t)) not in done]
    if done:
        log(f"{key}: resumed; {len(done)} points already checkpointed, {len(todo)} left")
    if not todo:
        log(f"{key}: nothing to do")
        return
    rows = []

    stop = threading.Event()
    last_progress = [t0]

    def progress(n):
        last_progress[0] = time.time()
        dt = time.time() - t0
        if n % FLUSH_EVERY == 0:
            _checkpoint(path, header, rows)
            rows.clear()
        if n % LOG_EVERY == 0:
            log(f"{key}: {n}/{len(todo)} done, {dt:.0f}s, {n / dt:.2f} tasks/s, "
                f"eta {(len(todo) - n) * dt / n / 60:.0f} min")

    STALL_SECS = 600  # 8x the heaviest single task (b3 d18, 74 s measured)

    def watchdog(pool):
        # Two failure modes on the shared host, both invisible to a naive
        # "is the process alive" check:
        #  (a) a worker the OS kills (OOM) after taking a task: CPython 3.10
        #      never re-queues the lost task and the parent waits forever for
        #      that result (deadlocked the 2026-12-04 host-01 run for 13 h);
        #  (b) a worker stuck in a futex (BLAS/allocator thread-pool
        #      deadlock): every process is "alive" but nothing completes
        #      (froze the 2026-12-05 e2b4 run at 775/800 with the host idle).
        # In both cases abort by killing the workers and the parent; the
        # checkpoint keeps the loss to the last FLUSH_EVERY tasks and a
        # rerun resumes where it stopped.
        while not stop.is_set():
            dead = any(p is not None and not p.is_alive() for p in pool._pool)
            stalled = (time.time() - last_progress[0]) > STALL_SECS
            if (dead or stalled) and not stop.is_set():
                why = ("a worker died" if dead
                       else f"no task completed for {STALL_SECS}s")
                log(f"{key}: ABORT ({why}); killing the run -- checkpointed to "
                    f"the last flush, rerun to resume")
                for p in pool._pool:
                    if p is not None:
                        try:
                            p.kill()
                        except OSError:
                            pass
                os.kill(os.getpid(), signal.SIGKILL)
            time.sleep(5)

    if procs > 1:
        with Pool(procs, maxtasksperchild=8) as pool:
            threading.Thread(target=watchdog, args=(pool,), daemon=True).start()
            for n, r in enumerate(pool.imap_unordered(worker, todo, chunksize=1), 1):
                rows.extend(r)
                progress(n)
            # Stop the watchdog before the with-block terminates the pool: the
            # terminated workers would otherwise read as "a worker died" and the
            # watchdog would SIGKILL a finished run before its last checkpoint
            # (seen 2026-12-08 at the end of e2b4; harmless there only because
            # 800 is a multiple of FLUSH_EVERY).
            stop.set()
        stop.set()
    else:
        for n, t in enumerate(todo, 1):
            rows.extend(worker(t))
            progress(n)
    _checkpoint(path, header, rows)
    log(f"{key}: done in {time.time() - t0:.1f}s")


def _csvname(key: str) -> str:
    return {
        "e1b2": "data_E1_alpha-beta-exponent-function.csv",
        "e1b3": "data_E1_alpha-beta-exponent-function.csv",
        "e2b23": "data_E2_alpha-beta-exponent-function.csv",
        "e2b4": "data_E2_alpha-beta-exponent-function.csv",
        "e3": "data_E3_alpha-beta-exponent-function.csv",
        "e4": "data_E4_alpha-beta-exponent-function.csv",
        "e1x": "data_E1x_alpha-beta-exponent-function.csv",
        "e4d": "data_E4d_alpha-beta-exponent-function.csv",
        "e5": "data_E5_alpha-beta-exponent-function.csv",
    }[key]


# ---- workers: defined at module level so they pickle for the process pool ---

def _e1_worker(task):
    b, depth, model, sigma, rep = task
    seed = sl.csvlog.seed(BASE_SEED, 1, b, depth, model, sigma, rep)
    rng = np.random.default_rng(seed)
    tree = sl.gametree.iid_leaves(b, depth, rng, dist="uniform")
    if model == "perfect":
        fn = ordering.perfect_order_fn(tree)
    elif model == "random":
        fn = None
    elif model == "absolute":
        fn = ordering.noise_order_fn(tree, sigma, seed, relative=False)
    elif model == "scale":
        fn = ordering.noise_order_fn(tree, sigma, seed, relative=True)
    else:
        raise ValueError(model)
    _, n = sl.gametree.alphabeta(tree, order=fn)
    return [[b, depth, model, sigma, rep, seed, n, ordering.tree_exp(n, depth)]]


def _e2_worker(task):
    b, theta, rep, depth = task
    seed = sl.csvlog.seed(BASE_SEED, 2, b, theta, rep)  # depth not in the seed key
    rng = np.random.default_rng(seed)
    tree = sl.gametree.iid_leaves(b, depth, rng, dist="uniform")
    fn = ordering.mallows_order_fn(tree, theta, seed)
    _, n = sl.gametree.alphabeta(tree, order=fn)
    return [[b, "mallows", theta, depth, rep, seed, n, ordering.tree_exp(n, depth)]]


def _e3_worker(task):
    b, rep = task
    seed = sl.csvlog.seed(BASE_SEED, 3, b, rep)
    rng = np.random.default_rng(seed)
    d = E3_DEPTHS[b]
    tree = sl.gametree.iid_leaves(b, d, rng, dist="uniform")
    levels = sl.gametree.level_values(tree)
    rows = []
    for k in range(1, d + 1):  # heights d-k = d-1 .. 0 (h=0: the leaves)
        rows.append([b, rep, seed, d, d - k, k % 2, k, float(levels[k].std())])
    return rows


def _e4_worker(task):
    b, eps, p, rep = task
    seed = sl.csvlog.seed(BASE_SEED, 4, b, eps, p, rep)
    rng = np.random.default_rng(seed)
    tree = sl.gametree.iid_leaves(b, E4_DEPTH, rng, dist="uniform")
    fn = ordering.mixed_order_fn(tree, eps, p, seed)
    _, n = sl.gametree.alphabeta(tree, order=fn)
    return [[b, E4_DEPTH, eps, p, rep, seed, n, ordering.tree_exp(n, E4_DEPTH)]]


def _e4d_worker(task):
    b, depth, eps, p, rep = task
    seed = sl.csvlog.seed(BASE_SEED, 4, b, depth, eps, p, rep)
    rng = np.random.default_rng(seed)
    tree = sl.gametree.iid_leaves(b, depth, rng, dist="uniform")
    fn = ordering.mixed_order_fn(tree, eps, p, seed)
    _, n = sl.gametree.alphabeta(tree, order=fn)
    return [[b, depth, eps, p, rep, seed, n, ordering.tree_exp(n, depth)]]


def _branch_dependent_leaves(b, d, rng):
    """Newborn-type branch-dependent terminal scores (scope check for the
    spread-decay mechanism).  Each (level k, branch j) pair carries a shared
    offset c_{k,j} ~ U[-w, w] (drawn once per pair, independent); the leaf at
    path (j_1,...,j_d) gets value
        clip(0.5 + sum_k c_{k,j_k} + eps, 0, 1),   eps ~ U[-n, n] iid.
    The scale w is fixed so that the branch offsets carry
    E5_BRANCH_FRAC of the iid U[0,1] leaf variance (1/12) and the noise the
    rest: d * w^2/3 = E5_BRANCH_FRAC/12,  (2n)^2/12 = (1-E5_BRANCH_FRAC)/12.
    """
    n_leaves = b ** d
    f = E5_BRANCH_FRAC
    w = (f / (4.0 * d)) ** 0.5
    n = ((1.0 - f) ** 0.5) / 2.0
    base = np.zeros(n_leaves)
    idx = np.arange(n_leaves)
    for k in range(1, d + 1):  # k = 1 at the root level
        c = rng.uniform(-w, w, size=b)
        jk = (idx // b ** (d - k)) % b
        base += c[jk]
    return np.clip(0.5 + base + rng.uniform(-n, n, size=n_leaves), 0.0, 1.0)


def _e5_worker(task):
    b, rep = task
    seed = sl.csvlog.seed(BASE_SEED, 5, b, rep)
    rng = np.random.default_rng(seed)
    d = E3_DEPTHS[b]
    tree = sl.gametree.GameTree(b, d, _branch_dependent_leaves(b, d, rng))
    levels = sl.gametree.level_values(tree)
    rows = []
    for k in range(1, d + 1):  # heights d-k = d-1 .. 0 (h=0: the leaves)
        rows.append([b, rep, seed, d, d - k, k % 2, k, float(levels[k].std())])
    return rows


# ---- experiments ---------------------------------------------------------------

def _e1_tasks(b, quick):
    models = [(m, 0.0) for m in ("perfect", "random")]
    models += [("absolute", s) for s in E1_SIGMAS]
    models += [("scale", s) for s in E1_SIGMAS]
    depths = [4] if quick else E1_DEPTHS[b]
    reps = range(3) if quick else range(E1_TREES)
    return [(b, d, m, s, r) for d in depths for m, s in models for r in reps]


def _e1x_tasks(quick):
    models = [("absolute", E1X_SIGMA), ("scale", E1X_SIGMA), ("random", 0.0)]
    depths = [4] if quick else E1X_DEPTHS
    reps = range(3) if quick else range(E1X_TREES)
    return [(E1X_B, d, m, s, r) for d in depths for m, s in models for r in reps]


def _e2_tasks(b, quick):
    thetas = [0.0, 1.0] if quick else E2_THETAS
    reps = range(3) if quick else range(E2_TREES)
    depth = 4 if quick else E2_DEPTH
    return [(b, t, r, depth) for t in thetas for r in reps]


def _e1b2(q):
    _run("e1b2", _e1_tasks(2, q), _e1_worker,
         ["b", "depth", "model", "sigma", "rep", "seed", "leaves", "exp"], q, PROCS)


def _e1b3(q):
    _run("e1b3", _e1_tasks(3, q), _e1_worker,
         ["b", "depth", "model", "sigma", "rep", "seed", "leaves", "exp"], q, PROCS)


def _e1x(q):
    _run("e1x", _e1x_tasks(q), _e1_worker,
         ["b", "depth", "model", "sigma", "rep", "seed", "leaves", "exp"], q, PROCS)


def _e2b23(q):
    _run("e2b23", _e2_tasks(2, q) + _e2_tasks(3, q), _e2_worker,
         ["b", "model", "theta", "depth", "rep", "seed", "leaves", "exp"], q, PROCS)


def _e2b4(q):
    _run("e2b4", _e2_tasks(4, q), _e2_worker,
         ["b", "model", "theta", "depth", "rep", "seed", "leaves", "exp"], q, PROCS)


def _e3(q):
    _run("e3", [(b, r) for b in (2, 3, 4) for r in range(2 if q else E3_TREES)],
         _e3_worker,
         ["b", "rep", "seed", "depth", "height", "parity", "level", "std"], q, PROCS)


def _e4(q):
    _run("e4", [(2, e, p, r) for e in (E4_EPS[:2] if q else E4_EPS)
                for p in (E4_P[:2] if q else E4_P)
                for r in range(3 if q else E4_TREES)],
         _e4_worker,
         ["b", "depth", "eps", "p", "rep", "seed", "leaves", "exp"], q, PROCS)


def _e4d(q):
    _run("e4d", [(2, dd, e, p, r) for dd in ([4] if q else E4D_DEPTHS)
                 for e in (E4_EPS[:2] if q else E4_EPS)
                 for p in (E4_P[:2] if q else E4_P)
                 for r in range(3 if q else E4_TREES)],
         _e4d_worker,
         ["b", "depth", "eps", "p", "rep", "seed", "leaves", "exp"], q, PROCS)


def _e5(q):
    _run("e5", [(b, r) for b in (2, 3, 4) for r in range(2 if q else E3_TREES)],
         _e5_worker,
         ["b", "rep", "seed", "depth", "height", "parity", "level", "std"], q, PROCS)


EXPERIMENTS = {"e1b2": _e1b2, "e1b3": _e1b3, "e2b23": _e2b23,
               "e2b4": _e2b4, "e3": _e3, "e4": _e4, "e1x": _e1x,
               "e4d": _e4d, "e5": _e5}
PROCS = 1  # set in main()


def timeone():
    """Time the two heaviest single trees (b=3 d=18, b=4 d=14) to set procs."""
    for label, task in [("b3 d18 absolute sigma=0.5", (3, 18, "absolute", 0.5, 0)),
                        ("b4 d14 mallows theta=1", (4, 1.0, 0))]:
        t0 = time.time()
        if label.startswith("b3"):
            _e1_worker(task)
        else:
            # run at the real depth
            seed = sl.csvlog.seed(BASE_SEED, 2, 4, 1.0, 0)
            rng = np.random.default_rng(seed)
            tree = sl.gametree.iid_leaves(4, E2_DEPTH, rng, dist="uniform")
            fn = ordering.mallows_order_fn(tree, 1.0, seed)
            sl.gametree.alphabeta(tree, order=fn)
        log(f"timeone {label}: {time.time() - t0:.1f}s")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default=",".join(EXPERIMENTS))
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--procs", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--data-dir", default=None,
                    help="write CSVs here instead of ../data (tests use this so "
                         "quick runs can never clobber the real data)")
    ap.add_argument("--write-env", metavar="LABEL", default=None)
    ap.add_argument("--timeone", action="store_true")
    a = ap.parse_args()
    PROCS = a.procs
    if a.data_dir:
        DATA = os.path.abspath(a.data_dir)
    t0 = time.time()
    if a.timeone:
        timeone()
    else:
        keys = [k.strip() for k in a.only.split(",") if k.strip()]
        for key in keys:
            if key not in EXPERIMENTS:
                raise SystemExit(f"unknown key {key!r}; valid: {sorted(EXPERIMENTS)}")
            EXPERIMENTS[key](a.quick)
        if a.write_env:
            sl.csvlog.write_env(os.path.join(DATA, f"env_{a.write_env}.txt"),
                                extra=f"run keys: {','.join(keys)}")
            log(f"wrote env_{a.write_env}.txt")
    log(f"done in {time.time() - t0:.1f}s")
