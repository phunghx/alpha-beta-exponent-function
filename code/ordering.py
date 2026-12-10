"""Ordering models: move-ordering quality as a parameter of alpha-beta.

The searchlib harness fixes the *tree*; these functions supply the *child
order* that alpha-beta sees at every visited node, via the `order` callable
`fn(k, j) -> [child indices]` of `searchlib.gametree.alphabeta`.  "Best first"
means: a MAX node sees its largest-valued child first, a MIN node its smallest
(the order that causes cut-offs as early as possible at that node).  `alphabeta`
calls `fn` exactly once per visited internal node, and a node is visited at
most once, so all per-node work here is computed lazily on demand.

Models
------
perfect
    Best child first at every node: Knuth-Moore's minimal tree (exponent sqrt(b)).
random
    Natural left-to-right order (`order=None` in searchlib).  With iid
    continuous leaves this is a uniformly random permutation at every node,
    i.e. Pearl's random-ordering model (exponent R_b).
absolute
    Rank children by  value + sigma * N(0,1)   (fixed absolute Gaussian noise).
scale
    Rank children by  value + sigma * spread(level) * N(0,1), the
    level-normalised (scale-relative) noise of the Stage 0 probe.
    spread(level) = std of ALL subtree values at that level, estimated from
    the tree itself (stated choice; the alternative is the E3 population
    estimate).
mallows
    Sample a rank permutation with the Mallows weights
        P(pi) = exp(-theta * d_K(pi, pi0)) / Z(theta),   pi0 = perfect rank order.
    STANDARD parameterisation: theta = 0  ->  uniform over all b! orders
    (Pearl's random ordering, exponent R_b);  theta -> inf  ->  pi0 (perfect,
    exponent sqrt(b));  the exponent is strictly decreasing in theta.  This is
    the convention fixed by BRIEF section 3 (R_b(0) = R_b, R_b(inf) = sqrt(b))
    and STAGE1 section 2.1, and it is the canonical Mallows model
    (Mallows 1957; Fligner & Verducci 1986).  The task note's "exp(-d/theta),
    theta -> 0 perfect" is the inverse-temperature variant; it is NOT what is
    implemented here -- see RESULTS.md, deviations.

Distance d_K (Kulczynski, prefix-overlap variant)
-------------------------------------------------
For permutations pi, pi0 of {0..b-1} let P(i) be the set of items the
permutation places in its top i positions.  Then
    d_K(pi, pi0) = (1/b) * sum_{i=1..b} (1 - |P_pi(i) cap P_pi0(i)| / i).
d_K = 0 iff pi = pi0, 0 < d_K <= 1 otherwise, and it is position-weighted
(disagreements near the top of the ranking weigh most).  "Kulczynski" is not
a standard permutation distance in the Mallows literature (the canonical
choices are Kendall tau, Cayley, Ulam, Hamming, Spearman -- see Ceberio et
al. 2015); this is the clearly-defined Kulczynski-type distance the project
uses.  The distance choice affects only the interpolation SHAPE, never the
endpoints (theta=0 uniform, theta->inf pi0) or the monotonicity, so the E2
success criteria are unaffected by it.  `kendall_table` provides the
canonical Kendall tau for cross-checks.

Noise streams
-------------
Every per-node random draw (noise value, Mallows sample, mixing decision) is
a deterministic function of (tree seed, level, node index, draw index): a
64-bit BLAKE2b digest of the position string (domain-separated by the tag
STREAM_TAG), mapped to (0,1) and, for the Gaussian noise, inverted through
the normal quantile (statistics.NormalDist.inv_cdf, pure Python).  Three
properties this buys:

  * independence: BLAKE2b is a cryptographic hash, so the draws at distinct
    positions behave as independent uniforms (tested in test_experiments.py:
    same-node and neighbouring-node draws are uncorrelated);
  * reproducibility: hashlib.blake2b is part of the Python standard library
    and gives identical digests on every platform and version, in any
    process order;
  * visit-order independence: the order at a node does not depend on the
    search's history, only on the tree seed and the node's position.

History (2026-12-08): the first version used zlib.crc32 of the same string.
CRC32 is affine over GF(2): for two strings of equal length,
crc(x) XOR crc(y) depends only on x XOR y.  The draws were therefore NOT
independent -- draw 0 and draw 1 at one node always differed by the fixed
mask 0x77073096, so the E4 safeguard coin and corruption coin shared their
top bit, and the top bits at neighbouring nodes agreed 94% of the time.
Every result produced with the crc32 stream (E1, E1x, E2, E4, E4d) ran a
model different from the stated one; see RESULTS.md and the paper's
experimental section.  E3 and E5 use no ordering draws and are unaffected.
The per-node numpy Generator of the first draft cost ~40 us/node; the
BLAKE2b stream costs ~1-2 us/node.
"""
from __future__ import annotations

import hashlib
import itertools
import math
import os
import re
import sys
import zlib
from statistics import NormalDist

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_COMMON = os.path.normpath(os.path.join(_HERE, "..", "common"))
if _COMMON not in sys.path:
    sys.path.insert(0, _COMMON)
import searchlib as sl  # noqa: E402

# ------------------------------------------------------------------ distances

def kulczynski_table(b: int):
    """All b! permutations of {0..b-1} with their Kulczynski (prefix-overlap)
    distance to the identity, as (perms, dists)."""
    perms = list(itertools.permutations(range(b)))
    dists = []
    for pi in perms:
        seen = set()
        total = 0.0
        for i in range(b):
            seen.add(pi[i])
            inter = len(seen & set(range(i + 1)))
            total += 1.0 - inter / (i + 1)
        dists.append(total / b)
    return perms, dists


def kendall_table(b: int):
    """All b! permutations with their Kendall tau (inversion count) against
    the identity -- the canonical Mallows distance, provided for cross-checks."""
    perms = list(itertools.permutations(range(b)))
    dists = []
    for pi in perms:
        inv = 0
        for i in range(b):
            for j in range(i + 1, b):
                if pi[i] > pi[j]:
                    inv += 1
        dists.append(float(inv))
    return perms, dists


# -------------------------------------------------------------------- Mallows

_MALLOW_PERMS = {}
_MALLOW_CACHE = {}


def _mallows_cdf(theta: float, b: int):
    """(perms, cdf) for the Mallows distribution at (theta, b), cached."""
    key = (b, theta)
    cached = _MALLOW_CACHE.get(key)
    if cached is None:
        perms, dists = kulczynski_table(b)
        if b not in _MALLOW_PERMS:
            _MALLOW_PERMS[b] = perms
        w = np.exp(-theta * np.asarray(dists, dtype=float))
        cdf = np.cumsum(w / w.sum())
        cdf[-1] = 1.0
        cached = (perms, cdf)
        _MALLOW_CACHE[key] = cached
    return cached


def sample_mallows(theta: float, b: int, rng) -> tuple:
    """Draw one permutation ~ Mallows(theta, pi0 = identity) using an
    externally supplied numpy Generator.  theta = 0 is exactly uniform over
    b!; theta -> inf concentrates on pi0."""
    perms, cdf = _mallows_cdf(theta, b)
    if theta == 0.0:
        return perms[int(rng.integers(len(perms)))]
    u = float(rng.random())
    idx = int(np.searchsorted(cdf, u, side="right"))
    return perms[min(idx, len(perms) - 1)]


# ----------------------------------------------------- position-based randoms

_C64 = 2.0 ** 64
_N01 = NormalDist()  # standard normal, for the quantile transform
STREAM_TAG = b"P46-order-v2"  # v1 was the (non-independent) crc32 stream


def _nuf(tree_seed: int, k: int, j: int, c: int) -> float:
    """A deterministic U(0,1) for position (tree seed, level k, node j, draw c).

    A 64-bit BLAKE2b digest of the position string, keyed by STREAM_TAG.
    Distinct positions give independent-looking uniforms (unlike the crc32
    stream of v1, which is affine and made same-length positions dependent);
    the digest is identical on every platform and Python version, so runs
    reproduce byte-for-byte and do not depend on the search's visit order.
    """
    h = int.from_bytes(
        hashlib.blake2b(f"{tree_seed}|{k}|{j}|{c}".encode(), digest_size=8,
                        key=STREAM_TAG).digest(), "big")
    return (h + 0.5) / _C64


def _nuf_crc32_v1(tree_seed: int, k: int, j: int, c: int) -> float:
    """The v1 stream (zlib.crc32), kept only so the dependence can be
    demonstrated in the tests and the audit; never used by the models."""
    h = zlib.crc32(f"{tree_seed}|{k}|{j}|{c}".encode())
    return (h + 1.0) / (2.0 ** 32 + 1.0)


def _ngauss(tree_seed: int, k: int, j: int, c: int) -> float:
    """A deterministic N(0,1) at the same position, by inverting the uniform
    through the normal quantile (probabilistic integral transform).
    NormalDist.inv_cdf is pure Python, so the result is bit-identical on every
    platform and version."""
    return _N01.inv_cdf(_nuf(tree_seed, k, j, c))


# ------------------------------------------------------------ order helpers

def _best_first(vals, desc: bool) -> list:
    """Child indices in best-first order for the node's player: MAX (desc)
    takes its largest-valued child first, MIN its smallest.  Insertion sort
    for b <= 4 (a numpy call is slower than the sort itself at this size).
    Ties keep the lower index first (probability-0 event on continuous
    leaves)."""
    b = len(vals)
    idx = list(range(b))
    if desc:
        for i in range(1, b):
            save = idx[i]
            v = vals[save]
            kk = i - 1
            while kk >= 0 and vals[idx[kk]] < v:
                idx[kk + 1] = idx[kk]
                kk -= 1
            idx[kk + 1] = save
    else:
        for i in range(1, b):
            save = idx[i]
            v = vals[save]
            kk = i - 1
            while kk >= 0 and vals[idx[kk]] > v:
                idx[kk + 1] = idx[kk]
                kk -= 1
            idx[kk + 1] = save
    return idx


def _rank_by(scores, desc: bool) -> list:
    """Indices ranked by the given scores, best (largest if desc, else
    smallest) first; ties keep the lower index first."""
    return _best_first(scores, desc)


# --------------------------------------------------------------- order callables

def perfect_order_fn(tree):
    """Best child first at every node (Knuth-Moore limit)."""
    b, d = tree.b, tree.d
    levels = sl.gametree.level_values(tree)

    def fn(k: int, j: int):
        kids = levels[k + 1][j * b:(j + 1) * b]
        return _best_first(kids, desc=(k % 2 == 0))

    return fn


def noise_order_fn(tree, sigma: float, tree_seed: int, relative: bool = False):
    """Rank children by true value plus Gaussian noise.

    absolute: noise ~ N(0, sigma^2);  scale: noise ~ N(0, (sigma*spread)^2)
    with spread = std of all subtree values at the children's level, estimated
    from this tree.  sigma = 0 degenerates to perfect order.
    """
    b, d = tree.b, tree.d
    levels = sl.gametree.level_values(tree)
    if relative:
        spreads = np.array([float(lv.std()) for lv in levels])
    else:
        spreads = None

    def fn(k: int, j: int):
        kids = levels[k + 1][j * b:(j + 1) * b]
        if sigma == 0.0:
            return _best_first(kids, desc=(k % 2 == 0))
        scale = sigma * (float(spreads[k + 1]) if relative else 1.0)
        scores = [float(kids[i]) + scale * _ngauss(tree_seed, k, j, i)
                  for i in range(b)]
        return _rank_by(scores, desc=(k % 2 == 0))

    return fn


def mallows_order_fn(tree, theta: float, tree_seed: int):
    """Mallows-theta order: at each node sample a rank permutation pi ~
    Mallows(theta, pi0 = perfect rank order) and examine the children in the
    order that pi assigns to the perfect positions.  theta = 0 gives a
    uniform random permutation at every node; theta -> inf gives perfect."""
    b, d = tree.b, tree.d
    levels = sl.gametree.level_values(tree)
    perms, cdf = _mallows_cdf(theta, b)

    def fn(k: int, j: int):
        kids = levels[k + 1][j * b:(j + 1) * b]
        order_p = _best_first(kids, desc=(k % 2 == 0))
        if theta == 0.0:
            idx = int(_nuf(tree_seed, k, j, 0) * len(perms))
        else:
            idx = min(int(np.searchsorted(cdf, _nuf(tree_seed, k, j, 0),
                                          side="right")), len(perms) - 1)
        pi = perms[idx]
        return [int(order_p[pi[i]]) for i in range(b)]

    return fn


def mixed_order_fn(tree, eps: float, p: float, tree_seed: int):
    """Safeguarded ordering advice (E4 / Theorem 3).

    The advice is the perfect order; with probability p it is CORRUPTED at a
    node, i.e. replaced by the worst order (the exact reverse of best-first;
    the brief's adversarial advice, "worst-case adversarial advice gives b^d,
    no better than plain minimax").  The safeguard mixes advice with random
    order at rate eps: at every node, independently,

      with prob eps      : SAFEGUARD -> a uniform random permutation
      with prob (1-eps)  : trust the advice slot:
                             with prob p       -> worst order (corrupted advice)
                             with prob 1 - p   -> best-first order (advice)

    so the per-node policy mixture is  eps * random  +  p(1-eps) * worst
    +  (1-p)(1-eps) * perfect.  Endpoints: eps = 0, p = 0 recovers pure
    perfect order (Knuth-Moore); eps = 1 is uniform random at every node
    regardless of p (the safeguard destroys the advice); eps = 0, p = 1 is
    pure adversarial order.  Note the corrupted weight p(1-eps) shrinks with
    the mixing rate -- that is the robustness content of the scheme.

    Predicted consistency/robustness curve (stated before the run; checked in
    make_figdata.py, E4):
      P1 consistency:   R(0, 0) = sqrt(b)  (finite depth: the exact Knuth-
                         Moore count b^ceil(d/2)+b^floor(d/2)-1 leaves)
      P2 nullification: R(1, p) = R_b for every p (full mixing destroys the
                         advice, corrupted or not)
      P3 monotone:      R(eps, p) non-decreasing in eps (each fixed p)
      P4 robustness:    R(eps, p) <= (1-eps) * R(0, p) + eps * R_b -- the
                         per-node policy is a (1-eps)/eps mixture of the
                         no-safeguard policy at the same p and of random order,
                         so the exponent is predicted to lie at most at the
                         convex combination of the two endpoints' exponents
    P4 is a stated prediction (heuristic upper bound), not a theorem; the
    Stage 2 proof obligations must settle it.  Monotonicity in p is NOT
    predicted: the corrupted (worst) policy need not be worse than random
    order in expectation, so the measured p-dependence is reported as data.
    """
    b, d = tree.b, tree.d
    levels = sl.gametree.level_values(tree)

    def fn(k: int, j: int):
        if _nuf(tree_seed, k, j, 0) < eps:
            # safeguard: a uniform random permutation (Fisher-Yates)
            perm = list(range(b))
            for i in range(b - 1, 0, -1):
                m = int(_nuf(tree_seed, k, j, 10 + i) * (i + 1))
                perm[i], perm[m] = perm[m], perm[i]
            return perm
        kids = levels[k + 1][j * b:(j + 1) * b]
        best = _best_first(kids, desc=(k % 2 == 0))
        if _nuf(tree_seed, k, j, 1) < p:
            return best[::-1]  # corrupted advice: worst order
        return best

    return fn


# ------------------------------------------------------- exponent / correction

def km_leaves(b: int, d: int) -> int:
    """Knuth-Moore minimal number of leaf evaluations under perfect ordering:
    b^ceil(d/2) + b^floor(d/2) - 1 (exact for every tree; see test suite)."""
    return b ** math.ceil(d / 2) + b ** math.floor(d / 2) - 1


def tree_exp(n_leaves: int, d: int) -> float:
    """Finite-depth exponent estimate for one tree: N_d^(1/d)."""
    return math.exp(math.log(float(n_leaves)) / d)


def richardson(e1: float, d1: int, e2: float, d2: int) -> float:
    """Richardson extrapolation under the 1/d convergence model
    e(d) = L + c/d, with d1 < d2.  Recovers L exactly for such sequences.

    Justification: N_d = C * R^d * (1 + o(1)) gives N_d^(1/d) = R * (C/R)^(1/d)
    = R + R*ln(C/R)/d + O(1/d^2), so the leading finite-depth bias is 1/d.
    """
    return e2 - d1 * (e1 - e2) / (d2 - d1)


def perfect_bias(b: int, d: int) -> float:
    """Exact finite-depth upward bias of the perfect-ordering exponent:
    km_leaves(b,d)^(1/d) - sqrt(b)  (closed form; > 0, shrinking in d)."""
    return km_leaves(b, d) ** (1.0 / d) - math.sqrt(b)


def aggregate_exp(rows) -> dict:
    """Mean / s.d. / s.e. of the per-tree exponents of one grid point."""
    x = np.array([float(r["exp"]) for r in rows])
    n = x.size
    if n == 0:
        return {"n": 0, "mean": float("nan"), "sd": float("nan"), "se": float("nan")}
    mean = float(x.mean())
    sd = float(x.std(ddof=1)) if n > 1 else 0.0
    se = sd / math.sqrt(n) if n > 1 else 0.0
    return {"n": n, "mean": mean, "sd": sd, "se": se}


def fit_loglinear(h, y) -> dict:
    """OLS of log(y) = a + r*h.  Returns the geometric decay rate exp(r) with
    a 95% c.i. (normal approximation on the slope, df = n-2 ignored at n>=10)."""
    h = np.asarray(h, dtype=float)
    ly = np.log(np.asarray(y, dtype=float))
    n = h.size
    hm, lym = h.mean(), ly.mean()
    sxx = float(np.sum((h - hm) ** 2))
    r = float(np.sum((h - hm) * (ly - lym)) / sxx)
    a = float(lym - r * hm)
    resid = ly - (a + r * h)
    se_r = math.sqrt(float(np.sum(resid ** 2)) / (n - 2)) / math.sqrt(sxx)
    return {"rate": math.exp(r),
            "rate_ci_lo": math.exp(r - 1.96 * se_r),
            "rate_ci_hi": math.exp(r + 1.96 * se_r),
            "slope": r, "slope_se": se_r, "n": n}


# ------------------------------------------------------------------- passport

def format_passport_row(claim: str, theory: str, run: str,
                        datafile: str, fig: str, value: str) -> str:
    """One markdown table row in the PASSPORT.md column order."""
    cells = [claim, theory, run, datafile, fig, value]
    return "| " + " | ".join(c.replace("|", "\\|") for c in cells) + " |"


def parse_passport_row(row: str) -> list:
    """Inverse of format_passport_row (splits on unescaped pipes)."""
    body = row.strip()
    if not (body.startswith("|") and body.endswith("|")):
        raise ValueError(f"not a passport row: {row!r}")
    parts = re.split(r"(?<!\\)\|", body[1:-1])
    return [p.strip().replace("\\|", "|") for p in parts]
