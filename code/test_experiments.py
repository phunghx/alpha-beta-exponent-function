"""Tests for the alpha-beta exponent as a function of move-ordering quality).

Run:  cd code && python3 -m pytest -q

Written BEFORE the experiment code (Stage 1.5 rule: tests first).  Every ordering
model gets an endpoint test; the exponent estimator and the finite-depth
correction get synthetic-sequence tests; seed policy and the passport row
format get determinism/format tests.

Convention note (see RESULTS.md, deviations): the Mallows parameter follows the
standard parameterisation P(pi) ~ exp(-theta * d(pi, pi0)), theta = 0 uniform,
theta -> inf perfect -- the convention fixed by BRIEF section 3
(R_b(0) = R_b, R_b(inf) = sqrt(b), strictly decreasing in theta) and STAGE1
section 2.1.  The task note's "exp(-d/theta), theta->0 perfect" is the inverse
parameterisation and is NOT what is implemented.
"""
from __future__ import annotations

import csv
import math
import os
import shutil
import subprocess
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "common"))
sys.path.insert(0, HERE)
import searchlib as sl  # noqa: E402
import ordering  # noqa: E402

BASE_SEED = 4600000


def _tree(b, d, seed, dist="uniform"):
    rng = np.random.default_rng(seed)
    return sl.gametree.iid_leaves(b, d, rng, dist=dist)


# ---------------------------------------------------------------- Mallows model

def test_kulczynski_table_hand_values():
    """The Kulczynski (prefix-overlap) distance against the identity, checked
    against values computed by hand:
      b=2:  (0,1) -> 0;        (1,0) -> 0.5
      b=3:  (0,1,2) -> 0;  (0,2,1) -> 1/6;  (1,0,2) -> 1/3;  (2,1,0) -> 0.5
    """
    perms, dists = ordering.kulczynski_table(2)
    d2 = dict(zip(perms, dists))
    assert d2[(0, 1)] == 0.0
    assert d2[(1, 0)] == pytest.approx(0.5)

    perms, dists = ordering.kulczynski_table(3)
    d3 = dict(zip(perms, dists))
    assert d3[(0, 1, 2)] == 0.0
    assert d3[(0, 2, 1)] == pytest.approx(1 / 6)
    assert d3[(1, 0, 2)] == pytest.approx(1 / 3)
    assert d3[(2, 1, 0)] == pytest.approx(0.5)
    # properties: zero only at the identity, in (0, 1] otherwise
    for p, dd in zip(perms, dists):
        assert (dd == 0.0) == (p == tuple(range(3)))
        assert 0.0 <= dd <= 1.0


def test_mallows_theta0_is_uniform():
    """theta = 0: every permutation is equally likely (Pearl's random ordering)."""
    perms, _ = ordering.kulczynski_table(4)
    index = {p: i for i, p in enumerate(perms)}
    rng = np.random.default_rng(sl.csvlog.seed(BASE_SEED, 900, "mallows-uniform"))
    counts = np.zeros(24)
    n = 24000
    for _ in range(n):
        pi = ordering.sample_mallows(0.0, 4, rng)
        counts[index[pi]] += 1
    expected = n / 24
    # 6 standard deviations of a multinomial cell: ~6*sqrt(n/24) ~ 190
    assert np.all(counts > expected - 6 * math.sqrt(expected))
    assert np.all(counts < expected + 6 * math.sqrt(expected))


def test_mallows_theta_large_is_perfect():
    """theta -> inf: the sample collapses onto pi0 (the perfect order)."""
    rng = np.random.default_rng(sl.csvlog.seed(BASE_SEED, 901, "mallows-perfect"))
    n = 2000
    identity = tuple(range(4))
    hits = sum(1 for _ in range(n) if ordering.sample_mallows(1e6, 4, rng) == identity)
    assert hits / n > 0.999
    # and the intermediate shape: per-permutation mass is monotone in the
    # distance (class totals are NOT, since the farthest class has 3 perms)
    rng2 = np.random.default_rng(sl.csvlog.seed(BASE_SEED, 902, "mallows-shape"))
    perms, dists = ordering.kulczynski_table(3)
    mult = {d: dists.count(d) for d in set(dists)}
    mass = {d: 0.0 for d in sorted(set(dists))}
    n2 = 20000
    for _ in range(n2):
        pi = ordering.sample_mallows(1.0, 3, rng2)
        mass[dict(zip(perms, dists))[pi]] += 1.0 / n2
    ds = sorted(mass)
    per_perm = [mass[d] / mult[d] for d in ds]
    assert all(a > b for a, b in zip(per_perm, per_perm[1:]))
    # larger theta concentrates more: mean distance decreases in theta
    def mean_dist(theta, m=4000):
        rr = np.random.default_rng(sl.csvlog.seed(BASE_SEED, 903, theta, "md"))
        return np.mean([dict(zip(perms, dists))[ordering.sample_mallows(theta, 3, rr)]
                        for _ in range(m)])
    assert mean_dist(0.1) > mean_dist(4.0)


def test_mallows_order_fn_endpoints():
    """Order-fn endpoints: theta=0 mean cost ~ random baseline; theta large mean
    cost ~ perfect (Knuth-Moore) count.  Natural left-to-right order on iid
    leaves is the random-ordering model (a uniform random permutation at every
    node), so it serves as the random baseline."""
    b, d = 2, 8
    n = 200
    seed0 = sl.csvlog.seed(BASE_SEED, 904, "ab-baseline")
    rng = np.random.default_rng(seed0)
    trees = [_tree(b, d, sl.csvlog.seed(seed0, i)) for i in range(n)]
    nat = np.array([sl.gametree.alphabeta(t, order=None)[1] for t in trees])
    unif = np.array([sl.gametree.alphabeta(t, order=ordering.mallows_order_fn(t, 0.0, sl.csvlog.seed(seed0, i)))[1]
                     for i, t in enumerate(trees)])
    big = np.array([sl.gametree.alphabeta(t, order=ordering.mallows_order_fn(t, 1e6, sl.csvlog.seed(seed0, i)))[1]
                    for i, t in enumerate(trees)])
    km = np.array([ordering.km_leaves(b, d) for _ in trees])

    def within4se(a, bvec):
        sa, sb = a.std(ddof=1), bvec.std(ddof=1)
        na, nb = a.size, bvec.size
        pooled = math.sqrt((na - 1) * sa**2 + (nb - 1) * sb**2) / math.sqrt(na + nb - 2)
        se = pooled * math.sqrt(1 / na + 1 / nb)
        return abs(a.mean() - bvec.mean()) < 4 * se

    assert within4se(unif, nat)          # theta=0 == random ordering
    assert np.all(big == km)             # theta->inf == perfect == Knuth-Moore, exactly


# ------------------------------------------------------- ordering model endpoints

def test_perfect_order_recovers_knuth_moore():
    """Perfect ordering recovers the Knuth-Moore minimal leaf count
    b^ceil(d/2) + b^floor(d/2) - 1 on EVERY tree.  Hand-computed anchors:
    b=2, d=3 -> 2^2 + 2^1 - 1 = 5;  b=3, d=2 -> 3 + 3 - 1 = 5;  b=2, d=4 -> 7."""
    assert ordering.km_leaves(2, 3) == 5
    assert ordering.km_leaves(3, 2) == 5
    assert ordering.km_leaves(2, 4) == 7
    assert ordering.km_leaves(4, 14) == 32767  # 2*4^7 - 1
    for b, d, n in [(2, 3, 20), (3, 2, 20), (2, 5, 10), (3, 4, 10)]:
        for i in range(n):
            t = _tree(b, d, sl.csvlog.seed(BASE_SEED, 905, b, d, i))
            val, cnt = sl.gametree.alphabeta(t, order=ordering.perfect_order_fn(t))
            assert cnt == ordering.km_leaves(b, d), (b, d, i, cnt)
            # and the root value is still the exact minimax value
            assert val == pytest.approx(sl.gametree.minimax(t)[0])


def test_perfect_matches_searchlib_builtin():
    """My perfect order fn agrees with searchlib's built-in 'perfect' on the
    same trees (count and root value)."""
    for i in range(10):
        t = _tree(2, 6, sl.csvlog.seed(BASE_SEED, 906, i))
        v1, c1 = sl.gametree.alphabeta(t, order="perfect")
        v2, c2 = sl.gametree.alphabeta(t, order=ordering.perfect_order_fn(t))
        assert (v1, c1) == (v2, c2)


def test_noise_sigma0_equals_perfect():
    """Zero-noise absolute/scale orderings degenerate to perfect order
    (scores = true values), hence the exact Knuth-Moore count."""
    for b, d in [(2, 3), (3, 2), (2, 4)]:
        for i in range(8):
            seed = sl.csvlog.seed(BASE_SEED, 907, b, d, i)
            t = _tree(b, d, seed)
            for rel in (False, True):
                fn = ordering.noise_order_fn(t, 0.0, seed, relative=rel)
                _, cnt = sl.gametree.alphabeta(t, order=fn)
                assert cnt == ordering.km_leaves(b, d)


def test_noise_large_sigma_is_random():
    """Absolute noise with sigma >> value spread makes the scores pure noise,
    so the mean cost equals the random-ordering (natural order) baseline
    within 4 pooled s.e."""
    b, d, n = 2, 8, 200
    seed0 = sl.csvlog.seed(BASE_SEED, 908, "noise-large")
    nat = []
    noisy = []
    for i in range(n):
        seed = sl.csvlog.seed(seed0, i)
        t = _tree(b, d, seed)
        nat.append(sl.gametree.alphabeta(t, order=None)[1])
        noisy.append(sl.gametree.alphabeta(
            t, order=ordering.noise_order_fn(t, 1e6, seed, relative=False))[1])
    nat, noisy = np.array(nat), np.array(noisy)
    pooled = math.sqrt(np.sum((nat - nat.mean())**2) + np.sum((noisy - noisy.mean())**2)) \
        / math.sqrt(2 * n - 2)
    se = pooled * math.sqrt(2 / n)
    assert abs(nat.mean() - noisy.mean()) < 4 * se


def test_mixed_scheme_endpoints():
    """Safeguarded mixing (E4): eps=0,p=0 is the pure advice (perfect -> exact
    Knuth-Moore count); eps=0,p=1 is pure adversarial advice (worst order: at
    least the Knuth-Moore minimum over ALL orders, at most the full b^d
    minimax scan); eps=1 is pure random order regardless of p (the advice is
    destroyed)."""
    for b, d in [(2, 4), (3, 3)]:
        for i in range(8):
            seed = sl.csvlog.seed(BASE_SEED, 909, b, d, i)
            t = _tree(b, d, seed)
            _, cnt = sl.gametree.alphabeta(t, order=ordering.mixed_order_fn(t, 0.0, 0.0, seed))
            assert cnt == ordering.km_leaves(b, d)
            _, cnt = sl.gametree.alphabeta(t, order=ordering.mixed_order_fn(t, 0.0, 1.0, seed))
            assert ordering.km_leaves(b, d) <= cnt <= b ** d, (b, d, i, cnt)
    b, d, n = 2, 8, 200
    seed0 = sl.csvlog.seed(BASE_SEED, 910, "mixed-random")
    nat, mix = [], []
    for i in range(n):
        seed = sl.csvlog.seed(seed0, i)
        t = _tree(b, d, seed)
        nat.append(sl.gametree.alphabeta(t, order=None)[1])
        mix.append(sl.gametree.alphabeta(
            t, order=ordering.mixed_order_fn(t, 1.0, 0.5, seed))[1])  # p irrelevant at eps=1
    nat, mix = np.array(nat), np.array(mix)
    pooled = math.sqrt(np.sum((nat - nat.mean())**2) + np.sum((mix - mix.mean())**2)) \
        / math.sqrt(2 * n - 2)
    se = pooled * math.sqrt(2 / n)
    assert abs(nat.mean() - mix.mean()) < 4 * se


# ------------------------------------------- independence of the per-node draws

def _top_bit_agreement(nuf, same_node: bool, n_seeds=64, levels=range(4, 14)):
    """Share of position pairs whose two draws fall on the same side of 1/2:
    draws 0 and 1 at one node (same_node) or draw 0 at nodes j and j+1."""
    agree = n = 0
    for rep in range(n_seeds):
        seed = sl.csvlog.seed(BASE_SEED, 911, rep)
        for k in levels:
            for j in range(min(2 ** k, 128) - 1):
                if same_node:
                    a, c = nuf(seed, k, j, 0), nuf(seed, k, j, 1)
                else:
                    a, c = nuf(seed, k, j, 0), nuf(seed, k, j + 1, 0)
                agree += (a < 0.5) == (c < 0.5)
                n += 1
    return agree / n, n


def test_draws_are_independent_and_v1_crc32_was_not():
    """The per-node draws must behave as independent uniforms.  The v1 crc32
    stream fails this (CRC32 is affine, so same-length positions differ by
    fixed XOR masks); the v2 BLAKE2b stream passes."""
    for same in (True, False):
        share, n = _top_bit_agreement(ordering._nuf, same)
        assert abs(share - 0.5) < 4 * 0.5 / math.sqrt(n), (same, share)
    share_v1, _ = _top_bit_agreement(ordering._nuf_crc32_v1, True)
    assert share_v1 == 1.0  # draw 0 and draw 1 shared their top bit
    share_v1, _ = _top_bit_agreement(ordering._nuf_crc32_v1, False)
    assert share_v1 > 0.9   # neighbouring nodes nearly always agreed


def test_mixed_scheme_b2_per_node_policy_matches_the_model():
    """For b=2 the only orders are best-first and its reverse, so the stated
    model eps*random + p(1-eps)*worst + (1-p)(1-eps)*perfect is best-first with
    probability eps/2 + (1-p)(1-eps).  Replay mixed_order_fn on a real tree and
    count, over all nodes, how often the examined order is best-first."""
    b, d = 2, 12
    for eps, p in [(0.5, 0.5), (0.25, 0.5), (0.5, 0.25), (0.1, 0.75)]:
        hits = n = 0
        for rep in range(6):
            seed = sl.csvlog.seed(BASE_SEED, 912, eps, p, rep)
            t = _tree(b, d, seed)
            levels = sl.gametree.level_values(t)
            fn = ordering.mixed_order_fn(t, eps, p, seed)
            for k in range(d):
                for j in range(2 ** k):
                    kids = levels[k + 1][2 * j:2 * j + 2]
                    best = ordering._best_first(kids, desc=(k % 2 == 0))
                    hits += fn(k, j) == best
                    n += 1
        want = eps / 2 + (1 - p) * (1 - eps)
        assert abs(hits / n - want) < 4 * math.sqrt(want * (1 - want) / n), \
            (eps, p, hits / n, want)


# ------------------------------------------------- exponent and correction tests

def test_exponent_estimator_recovers_r2_and_sqrt2():
    """On an exact geometric sequence N_d = r^d the estimator log(N)/d returns
    r for r = R_2 = 1.6180... and r = sqrt(2) = 1.4142... (and R_3, R_4)."""
    for r in (sl.gametree.branching_factor(2), math.sqrt(2),
              sl.gametree.branching_factor(3), sl.gametree.branching_factor(4)):
        for d in (8, 12, 14, 16, 20):
            assert ordering.tree_exp(r**d, d) == pytest.approx(r, rel=1e-12)
    # and the closed-form constants themselves
    assert sl.gametree.branching_factor(2) == pytest.approx(1.618034, abs=1e-5)
    assert sl.gametree.branching_factor(3) == pytest.approx(2.1479, abs=1e-3)
    assert sl.gametree.branching_factor(4) == pytest.approx(2.6297, abs=1e-3)


def test_exponent_estimator_finite_depth_prefactor():
    """N_d = c * r^d with c > 1: the finite-depth estimate is biased UPWARD by
    c^(1/d) - 1 (the 3-8% upward bias the brief reports for random ordering),
    and the bias shrinks with depth."""
    r = sl.gametree.branching_factor(2)
    c = 1.5
    e24 = ordering.tree_exp(c * r**24, 24)
    e48 = ordering.tree_exp(c * r**48, 48)
    assert e24 > r                       # upward bias
    assert e48 > r
    assert abs(e48 - r) < abs(e24 - r)   # bias shrinks with depth
    assert ordering.tree_exp(2.0 * r**24, 24) > e24  # larger prefactor, larger bias


def test_richardson_recovers_limit():
    """For e_d = L + c/d exactly, Richardson on (d1, d2) recovers L."""
    L, c = 1.618034, 0.41
    for d1, d2 in [(12, 14), (18, 20), (8, 10)]:
        e1, e2 = L + c / d1, L + c / d2
        assert ordering.richardson(e1, d1, e2, d2) == pytest.approx(L, abs=1e-12)


def test_knuth_moore_finite_depth_bias_is_upward():
    """The exact perfect-ordering finite-depth exponent is ABOVE sqrt(b)
    (upward bias), shrinking with depth -- the correction must remove it."""
    for b, d in [(2, 8), (2, 14), (2, 20), (3, 8), (3, 18), (4, 14)]:
        e = ordering.km_leaves(b, d) ** (1.0 / d)
        assert e > math.sqrt(b)
    assert ordering.km_leaves(2, 20)**(1/20) < ordering.km_leaves(2, 8)**(1/8)


# ----------------------------------------------------------------- seed policy

def _quick(key, data_dir):
    # --data-dir is mandatory: a quick run into the real data/ would clobber
    # the production CSVs (that happened to data_E3/data_E4 on 2026-12-05).
    subprocess.run([sys.executable, os.path.join(HERE, "run_experiments.py"),
                    "--quick", "--only", key, "--procs", "1",
                    "--data-dir", str(data_dir)],
                   check=True, cwd=HERE)


def test_quick_run_writes_expected_csvs(tmp_path):
    expect = {
        "e1b2": ("data_E1_alpha-beta-exponent-function.csv",
                 ["b", "depth", "model", "sigma", "rep", "seed", "leaves", "exp"]),
        "e2b23": ("data_E2_alpha-beta-exponent-function.csv",
                  ["b", "model", "theta", "depth", "rep", "seed", "leaves", "exp"]),
        "e3": ("data_E3_alpha-beta-exponent-function.csv",
               ["b", "rep", "seed", "depth", "height", "parity", "level", "std"]),
        "e4": ("data_E4_alpha-beta-exponent-function.csv",
               ["b", "depth", "eps", "p", "rep", "seed", "leaves", "exp"]),
    }
    for key, (name, header) in expect.items():
        _quick(key, tmp_path)
        rows = sl.csvlog.read_csv(os.path.join(tmp_path, name))
        assert rows, key
        assert set(header) <= set(rows[0]), key


def test_seeds_are_derived_from_parameters(tmp_path):
    """Every row's seed equals csvlog.seed(4600000, exp, *params) recomputed
    here from the row's own parameters -- the house seed policy."""
    for key in ("e1b2", "e2b23", "e3", "e4"):
        _quick(key, tmp_path)
    rows = sl.csvlog.read_csv(os.path.join(tmp_path, "data_E1_alpha-beta-exponent-function.csv"))
    for r in rows:
        want = sl.csvlog.seed(BASE_SEED, 1, int(r["b"]), int(r["depth"]),
                              r["model"], float(r["sigma"]), int(r["rep"]))
        assert int(r["seed"]) == want, r
    rows = sl.csvlog.read_csv(os.path.join(tmp_path, "data_E2_alpha-beta-exponent-function.csv"))
    for r in rows:
        want = sl.csvlog.seed(BASE_SEED, 2, int(r["b"]), float(r["theta"]), int(r["rep"]))
        assert int(r["seed"]) == want, r
    rows = sl.csvlog.read_csv(os.path.join(tmp_path, "data_E3_alpha-beta-exponent-function.csv"))
    for r in rows:
        want = sl.csvlog.seed(BASE_SEED, 3, int(r["b"]), int(r["rep"]))
        assert int(r["seed"]) == want, r
    rows = sl.csvlog.read_csv(os.path.join(tmp_path, "data_E4_alpha-beta-exponent-function.csv"))
    for r in rows:
        want = sl.csvlog.seed(BASE_SEED, 4, int(r["b"]), float(r["eps"]),
                              float(r["p"]), int(r["rep"]))
        assert int(r["seed"]) == want, r


def test_same_params_give_identical_csv_bytes(tmp_path):
    """Same params -> same seeds -> byte-identical CSVs across runs."""
    for key in ("e1b2", "e4"):
        _quick(key, tmp_path)
        name = {"e1b2": "data_E1_alpha-beta-exponent-function.csv",
                "e4": "data_E4_alpha-beta-exponent-function.csv"}[key]
        path = os.path.join(tmp_path, name)
        with open(path, "rb") as fh:
            first = fh.read()
        _quick(key, tmp_path)
        with open(path, "rb") as fh:
            second = fh.read()
        assert first == second, key


# ------------------------------------------------------------------- merge hosts

def test_merge_hosts_rebuilds_exact_grid(tmp_path, monkeypatch):
    """merge_hosts merges the two hosts' E1/E2 CSVs into the canonical files:
    exactly the (here: tiny patched) grid, smoke-grid junk dropped, duplicates
    and seed mismatches fatal, rows in grid order, csvlog byte format."""
    import merge_hosts as mh
    import run_experiments as rx
    monkeypatch.setattr(rx, "E1_DEPTHS", {2: [8], 3: [8]})
    monkeypatch.setattr(rx, "E1_TREES", 3)
    monkeypatch.setattr(rx, "E2_THETAS", [0.0, 1.0])
    monkeypatch.setattr(rx, "E2_TREES", 3)
    monkeypatch.setattr(rx, "E2_DEPTH", 4)

    data_dir, host01 = tmp_path / "data", tmp_path / "host01"
    for d in (data_dir, host01):
        d.mkdir()

    def run_into(tasks, worker, hdr, path):
        rows = [r for t in tasks for r in worker(t)]
        sl.csvlog.write_csv(str(path), hdr, rows)

    e1_2, e1_3 = rx._e1_tasks(2, False), rx._e1_tasks(3, False)
    e1_all = e1_2 + e1_3
    run_into(e1_2, rx._e1_worker, mh.E1_HDR, data_dir / "e1_host02.csv")
    run_into(e1_3, rx._e1_worker, mh.E1_HDR,
             host01 / "data_E1_alpha-beta-exponent-function.csv")
    # smoke-grid junk (depth 4), as the server-side pytest left in the file
    with open(host01 / "data_E1_alpha-beta-exponent-function.csv",
              "a", newline="") as fh:
        w = csv.writer(fh)
        for t in rx._e1_tasks(3, True):
            w.writerow(rx._e1_worker(t)[0])

    e2_all = [t for b in (2, 3, 4) for t in rx._e2_tasks(b, False)]
    run_into(e2_all[:12], rx._e2_worker, mh.E2_HDR, data_dir / "e2_host02.csv")
    run_into(e2_all[12:], rx._e2_worker, mh.E2_HDR,
             host01 / "data_E2_alpha-beta-exponent-function.csv")
    # collision junk: a real grid id with the wrong depth (as the server
    # pytest's quick grid left in the host-01 E2 file on 2026-12-05)
    with open(host01 / "data_E2_alpha-beta-exponent-function.csv",
              "a", newline="") as fh:
        csv.writer(fh).writerow(["4", "mallows", "0.0", "6", "0", "12345", "65", "2.0"])

    mh.merge_e1(str(data_dir), str(host01))
    mh.merge_e2(str(data_dir), str(host01))

    got1 = list(csv.reader(open(data_dir / "data_E1_alpha-beta-exponent-function.csv",
                                newline="")))
    assert got1[0] == mh.E1_HDR
    ids1 = [tuple(r[c] for c in (0, 1, 2, 3, 4)) for r in got1[1:]]
    want_ids1 = [tuple(str(x) for x in t) for t in e1_all]
    assert ids1 == want_ids1, "E1: wrong rows or order"
    got2 = list(csv.reader(open(data_dir / "data_E2_alpha-beta-exponent-function.csv",
                                newline="")))
    assert got2[0] == mh.E2_HDR
    ids2 = [tuple(r[c] for c in (0, 2, 4)) for r in got2[1:]]
    want_ids2 = [tuple(str(x) for x in (t[0], t[1], t[2])) for t in e2_all]
    assert ids2 == want_ids2, "E2: wrong rows or order"

    # a duplicate grid point is fatal
    with open(host01 / "data_E1_alpha-beta-exponent-function.csv",
              "a", newline="") as fh:
        fh.write(open(data_dir / "e1_host02.csv", newline="").readlines()[1])
    with pytest.raises(AssertionError, match="duplicate"):
        mh.merge_e1(str(data_dir), str(host01))
    # a seed mismatch is fatal
    bad = list(csv.reader(open(data_dir / "e1_host02.csv", newline="")))
    bad[1][5] = str(int(bad[1][5]) + 1)
    with open(data_dir / "e1_host02.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        for r in bad:
            w.writerow(r)
    with pytest.raises(AssertionError, match="seed mismatch"):
        mh.merge_e1(str(data_dir), str(host01))


# ------------------------------------------------------------------ passport fmt

def test_passport_rows_parseable():
    """format_passport_row produces a 6-cell markdown row that parses back."""
    row = ordering.format_passport_row(
        claim="E1 mean exponent, b=2, d=16, absolute sigma=0.02",
        theory="Thm 1",
        run="`run_experiments.py --only e1b2` (host-01)",
        datafile="`data/data_E1_alpha-beta-exponent-function.csv` (cols b,depth,model,sigma,exp)",
        fig="`figdata/fig_e1.tex`",
        value="1.4912 +- 0.0031 (100 trees)",
    )
    cells = ordering.parse_passport_row(row)
    assert len(cells) == 6
    assert cells[1] == "Thm 1"
    assert "b=2" in cells[0]
    assert cells[5].startswith("1.4912")
    # a pipe in a cell must survive the round trip
    row2 = ordering.format_passport_row("a|b", "T", "r", "f", "g", "v")
    cells2 = ordering.parse_passport_row(row2)
    assert cells2[0] == "a|b"


# ------------------------------------------------------------------- E3 fit tool

def test_e3_fit_recovers_geometric_rate():
    """log-linear fit on synthetic std_h = A * rate^h (+1% noise) recovers the
    rate inside its 95% c.i., and the c.i. excludes 1 (genuine decay)."""
    rng = np.random.default_rng(sl.csvlog.seed(BASE_SEED, 911, "e3-synthetic"))
    rate, A = 0.83, 0.3
    h = np.arange(1, 13)
    std = A * rate**h * (1 + 0.01 * rng.standard_normal(h.size))
    fit = ordering.fit_loglinear(h, std)
    assert fit["rate_ci_lo"] < rate < fit["rate_ci_hi"]
    assert fit["rate_ci_lo"] > 0 and fit["rate_ci_hi"] < 1  # decay, not growth
    assert abs(fit["rate"] - rate) < 0.03


# --------------------------------------------------------------- leaf generator

def test_iid_leaves_are_uniform():
    """The leaf generator (Pearl's model) gives iid U[0,1): bounds and mean."""
    t = _tree(2, 10, sl.csvlog.seed(BASE_SEED, 912, "leaves"))
    v = t.leaves
    assert v.min() >= 0.0 and v.max() < 1.0
    assert abs(v.mean() - 0.5) < 0.01
    assert t.b**t.d == v.size
