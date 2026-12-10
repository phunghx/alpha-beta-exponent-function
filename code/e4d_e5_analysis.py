"""e4d_e5_analysis.py -- post-review follow-ups E4d and E5.

Reviewer questions (2026-12-07 simulated review):
  * item 8 (P3 dip): E4 measured the safeguarded frontier at b=2, depth 16,
    and the p>=0.25 curves dip at intermediate epsilon (P3 not met).
    E4d re-runs the same grid at the two larger depths 20 and 24 to show
    whether the dip persists as depth grows (it is a property of the
    corrupted policy, not of finite depth, if it persists).
  * item 8 (spread mechanism): E3's geometric spread decay was measured
    under the iid leaf model.  E5 measures the same per-level spread under
    a Newborn-type branch-dependent value model (shared per-branch offsets
    carry 60% of the leaf variance), to check that the mechanism behind
    lem:spread does not rest on the iid assumption.

Both are post-review follow-ups, NOT pre-registered: they answer specific
reviewer questions on the same grids the pre-registered runs used.  This
script aggregates the server CSVs (data_E4d_*.csv, data_E5_*.csv) and
writes data/summary_E4d.md, data/summary_E5.md and data/summary_E4_collapse.md.

Rerun note (2026-12-08, second simulated review): E4 and E4d were rerun with
the v2 BLAKE2b draw stream of ordering.py.  The v1 crc32 stream coupled the
safeguard and corruption coins, and the "dip" was that artifact (see
data/archive_crc32_v1/README.md).  For b=2 the safeguarded model is the
two-permutation model with q = eps/2 + (1-eps)(1-p) (Theorem safeguard (iv)),
so every (eps, p) cell must lie on one curve rho_2(q); analyze_collapse tests
that, and the monotonicity of that curve in q.
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "common"))
sys.path.insert(0, HERE)
import make_figdata as mf  # noqa: E402

SLUG = mf.SLUG
E4D_EPS = [0.0, 0.1, 0.25, 0.5, 0.75, 1.0]
E4D_P = [0.0, 0.25, 0.5, 0.75, 1.0]
E5_DEPTHS = {2: 16, 3: 14, 4: 12}
# E3 (iid) and AKDN-theory per-ply rates, for comparison.
E3_RATE = {2: 0.8075, 3: 0.7122, 4: 0.6618}
THEO_RATE = {2: 0.8090, 3: 0.7160, 4: 0.6574}


def _load(name):
    return mf.load(f"data_{name}_{SLUG}.csv")


def _random_baseline(depth):
    """Random-ordering baseline at the depth, from the E1 (d<=20) and E1x
    (d=22..26) runs: 100 trees, b=2."""
    for f in ("E1", "E1x"):
        rr = _load(f)
        if rr is None:
            continue
        g = mf.group(rr, ["b", "depth", "model"])
        st = mf.stats(g.get(("2", str(depth), "random"), []))
        if st["n"]:
            return st
    return None


def analyze_e4d(rows):
    out = []
    out.append("## E4d (rerun with the v2 draw stream): the frontier at larger depth\n")
    out.append(f"Same grid as E4 (b=2, eps x p, 64 trees per cell) at depths "
               f"20 and 24.  Per cell: mean and standard error of the "
               f"per-tree exponent N_d^(1/d).\n")
    g = mf.group(rows, ["depth", "eps", "p"])
    depths = sorted({str(r["depth"]) for r in rows}, key=int)
    for dd in depths:
        out.append(f"### depth {dd}\n")
        out.append("| eps \\ p | " + " | ".join(f"p={p}" for p in E4D_P) + " |")
        out.append("|---" * (len(E4D_P) + 1) + "|")
        table = {}
        for e in E4D_EPS:
            row = []
            for p in E4D_P:
                st = mf.stats(g.get((dd, repr(e), repr(p)), [])
                              or g.get((dd, f"{e}", f"{p}"), []))
                table[(e, p)] = st
                row.append(f"{st['mean']:.4f}" if st["n"] else "-")
            out.append(f"| {e} | " + " | ".join(row) + " |")
        out.append("")
        # P3: monotone non-decreasing in eps for each fixed p; the
        # reviewer question is whether the V-shaped dip (interior minimum
        # with recovery towards eps=1) persists at these depths.
        out.append("P3 check (monotone non-decreasing in eps, per fixed p):")
        for p in E4D_P:
            seq = list(zip(E4D_EPS, [table[(e, p)] for e in E4D_EPS]))
            viol = []
            for (e1, s1), (e2, s2) in zip(seq, seq[1:]):
                if s2["mean"] < s1["mean"] - max(2 * math.hypot(s1["se"], s2["se"]), 1e-9):
                    viol.append((e1, e2, s1["mean"] - s2["mean"]))
            mono = "MONOTONE non-decreasing" if not viol else "DECREASES (P3 violated)"
            out.append(f"- p={p}: {mono}"
                       + ("" if not viol else
                          f" (drops {', '.join(f'{a}->{b}: -{m:.4f}' for a, b, m in viol)},"
                          f" each beyond 2 combined se)"))
            # V-shape signature: interior minimum strictly below BOTH
            # endpoints (the p=0 curve is monotone increasing, the p=1
            # curve monotone decreasing; only a true interior minimum is
            # the dip the reviewer asked about).
            interior = [ (e, s) for e, s in seq if e != 0.0 and e != 1.0 ]
            e_min, s_min = min(interior, key=lambda t: t[1]["mean"])
            s0, s_end = seq[0][1], seq[-1][1]
            m_lo = s0["mean"] - s_min["mean"]
            m_hi = s_end["mean"] - s_min["mean"]
            se_lo = math.hypot(s0["se"], s_min["se"])
            se_hi = math.hypot(s_end["se"], s_min["se"])
            vshape = (m_lo > 2 * se_lo) and (m_hi > 2 * se_hi)
            out.append(f"  - interior min at eps={e_min} "
                       f"({s_min['mean']:.4f}); vs eps=0 "
                       f"({s0['mean']:.4f}): {m_lo:+.4f} "
                       f"({m_lo / se_lo:.1f} se); vs eps=1 "
                       f"({s_end['mean']:.4f}): {m_hi:+.4f} "
                       f"({m_hi / se_hi:.1f} se): "
                       f"{'DIP PRESENT (below both endpoints)' if vshape else 'no dip (monotone-side)'}")
        # One-dimensional account: the per-node policy is the mixture
        # eps*random + p(1-eps)*worst + (1-p)(1-eps)*perfect, so the
        # reproduction-averaging (naive) prediction is
        #   log R_naive = eps*log R_random + p(1-eps)*log R_worst
        #                 + (1-p)(1-eps)*log R_perfect
        # with the three endpoint rates measured at this depth.
        r_perf = table[(0.0, 0.0)]["mean"]
        r_worst = table[(0.0, 1.0)]["mean"]
        r_rand = sum(table[(1.0, p)]["mean"] for p in E4D_P) / len(E4D_P)
        out.append("\nReproduction-averaging (naive) prediction, p=0.5 "
                   f"(R_perfect={r_perf:.4f}, R_worst={r_worst:.4f}, "
                   f"R_random={r_rand:.4f} at depth {dd}):")
        out.append("| eps | measured | naive | measured - naive |")
        out.append("|---|---|---|---|")
        for e in E4D_EPS:
            m = table[(e, 0.5)]["mean"]
            log_naive = (e * math.log(r_rand)
                         + 0.5 * (1 - e) * math.log(r_worst)
                         + 0.5 * (1 - e) * math.log(r_perf))
            out.append(f"| {e} | {m:.4f} | {math.exp(log_naive):.4f} "
                       f"| {m - math.exp(log_naive):+.4f} |")
        out.append("")
        # P1 / P2 endpoints at this depth.
        p1 = table[(0.0, 0.0)]
        p2 = [table[(1.0, p)]["mean"] for p in E4D_P]
        out.append(f"- P1: R(0,0) = {p1['mean']:.4f} (sqrt(2) = "
                   f"{math.sqrt(2):.4f}; finite-depth offset "
                   f"{p1['mean'] - math.sqrt(2):+.4f})")
        base = _random_baseline(int(dd))
        if base:
            dev = max(abs(v - base["mean"]) for v in p2)
            out.append(f"- P2: R(1,p) = {', '.join(f'{v:.4f}' for v in p2)}; "
                       f"random baseline at depth {dd} is "
                       f"{base['mean']:.4f} +- {base['se']:.4f} "
                       f"({base['n']} trees); max deviation {dev:.4f}")
        else:
            out.append(f"- P2: R(1,p) = {', '.join(f'{v:.4f}' for v in p2)} "
                       f"(no random baseline at this depth)")
        out.append("")
    with open(os.path.join(mf.DATA, "summary_E4d.md"), "w") as fh:
        fh.write("\n".join(out) + "\n")
    return out


def analyze_collapse():
    """Theorem safeguard (iv): for b=2, R(eps, p) = rho_2(q) with
    q = eps/2 + (1-eps)(1-p).  Per depth: list every cell by q, test that
    cells sharing a q agree (z = |difference| / combined s.e.), and test that
    the q-averaged exponent is decreasing in q (Conjecture mono at b=2)."""
    out = ["# E4 / E4d data collapse onto rho_2(q), b=2\n",
           "q = eps/2 + (1-eps)(1-p); per cell: mean and s.e. of the per-tree exponent.\n"]
    sources = []
    e4 = _load("E4")
    if e4 is not None:
        sources.append((str(e4[0]["depth"]), e4))
    e4d = _load("E4d")
    if e4d is not None:
        for dd in sorted({str(r["depth"]) for r in e4d}, key=int):
            sources.append((dd, [r for r in e4d if str(r["depth"]) == dd]))
    for dd, rows in sources:
        g = mf.group(rows, ["eps", "p"])
        byq = {}
        cells = []
        for (es, ps_), rr in g.items():
            st = mf.stats(rr)
            if not st["n"]:
                continue
            e, p = float(es), float(ps_)
            q = round(e / 2 + (1 - e) * (1 - p), 6)
            cells.append((q, st, e, p))
            byq.setdefault(q, []).append(st)
        n_cells = len(cells)
        complete = n_cells == len(E4D_EPS) * len(E4D_P)
        out.append(f"## depth {dd} ({n_cells} cells{'' if complete else ', INCOMPLETE'})\n")
        out.append("| q | cells | mean exponent (cell average) | max pairwise z |")
        out.append("|---|---|---|---|")
        qs = sorted(byq)
        avg = []
        zmax_all = 0.0
        for q in qs:
            L = byq[q]
            m = sum(x["mean"] for x in L) / len(L)
            avg.append(m)
            z = 0.0
            for a in L:
                for c in L:
                    se = math.hypot(a["se"], c["se"])
                    if se > 0:
                        z = max(z, abs(a["mean"] - c["mean"]) / se)
            zmax_all = max(zmax_all, z)
            out.append(f"| {q:.4f} | {len(L)} | {m:.4f} | {z:.2f} |")
        incr = [(qs[i], qs[i + 1]) for i in range(len(qs) - 1) if avg[i + 1] > avg[i]]
        # Cochran's Q homogeneity test on the q = 1/2 cells, whose law is
        # exactly the uniform ordering (Theorem safeguard (iv)).
        half = [x for x in byq.get(0.5, []) if x["se"] > 0]
        if len(half) > 1:
            w = [1 / x["se"] ** 2 for x in half]
            mbar = sum(wi * x["mean"] for wi, x in zip(w, half)) / sum(w)
            Qh = sum(((x["mean"] - mbar) / x["se"]) ** 2 for x in half)
            try:
                from scipy.stats import chi2 as _chi2
                pv = f"{_chi2.sf(Qh, len(half) - 1):.3f}"
            except Exception:  # scipy absent: report Q and dof only
                pv = "n/a"
            out.append(f"- q = 1/2 cells (law identical: uniform ordering): n = {len(half)}, "
                       f"weighted mean {mbar:.4f}, Cochran Q = {Qh:.2f} on {len(half) - 1} dof, "
                       f"p = {pv}")
        out.append(f"\n- distinct q values: {len(qs)}; largest z among cells sharing a q: "
                   f"{zmax_all:.2f}")
        out.append(f"- q-averaged exponent decreasing in q: "
                   f"{'YES' if not incr else 'NO, increases at ' + str(incr)}\n")
    with open(os.path.join(mf.DATA, "summary_E4_collapse.md"), "w") as fh:
        fh.write("\n".join(out) + "\n")
    return out


def _logfit(hs, means):
    """log(std) = a + r h, plain OLS on the pooled per-level means -- the
    same fit as the E3 summary (mf.ols_slope)."""
    r, se_r, a = mf.ols_slope(hs, [math.log(m) for m in means])
    rate = math.exp(r)
    lo = math.exp(r - 1.96 * se_r)
    hi = math.exp(r + 1.96 * se_r)
    y = np.array([math.log(m) for m in means])
    yhat = a + r * np.array(hs, dtype=float)
    ss_res = float(((y - yhat) ** 2).sum())
    ss_tot = float(((y - y.mean()) ** 2).sum())
    r2 = 1 - ss_res / ss_tot if ss_tot > 0 else float("nan")
    return a, r, se_r, rate, lo, hi, r2


def analyze_e5(rows):
    out = []
    out.append("## E5: spread decay under branch-dependent values\n")
    out.append("Newborn-type value model: each (level, branch) pair carries a "
               "shared offset (60% of the iid U[0,1] leaf variance in total), "
               "plus iid leaf noise (40%); values clipped to [0,1].  Depths as "
               "in E3 (b=2: d=16, b=3: d=14, b=4: d=12), 32 trees per b.  "
               "Per level: std of the node values, pooled over trees.\n")
    g = mf.group(rows, ["b"])
    for b in ("2", "3", "4"):
        d = E5_DEPTHS[int(b)]
        rows_b = g.get((b,), [])
        out.append(f"### b = {b} (d = {d})\n")
        out.append("| height | mean std | se |")
        out.append("|---|---|---|")
        hs, means, ses = [], [], []
        for h in range(0, d):
            col = [float(r["std"]) for r in rows_b if int(r["height"]) == h]
            m = float(np.mean(col))
            se = float(np.std(col, ddof=1) / math.sqrt(len(col)))
            out.append(f"| {h} | {m:.4f} | {se:.4f} |")
            if h >= 1:
                hs.append(h)
                means.append(m)
                ses.append(se)
        a, r, se_r, rate, lo, hi, r2 = _logfit(hs, means)
        out.append(f"\nlog-linear fit over h = 1..{d - 1}: rate = {rate:.4f} "
                   f"per ply, 95% c.i. [{lo:.4f}, {hi:.4f}] "
                   f"(slope {r:+.4f} +- {se_r:.4f}, R^2 = {r2:.4f})")
        out.append(f"E3 (iid) rate {E3_RATE[int(b)]:.4f}; AKDN-theory rate "
                   f"{THEO_RATE[int(b)]:.4f}.  Deviation from E3: "
                   f"{(rate - E3_RATE[int(b)]) / E3_RATE[int(b)] * 100:+.1f}%")
        inside = 0 < lo and hi < 1
        out.append(f"**E5 verdict b={b}: "
                   f"{'MET' if inside else 'NOT MET'}** (geometric decay: "
                   f"c.i. inside (0, 1))\n")
    with open(os.path.join(mf.DATA, "summary_E5.md"), "w") as fh:
        fh.write("\n".join(out) + "\n")
    return out


def main():
    e4d = _load("E4d")
    if e4d is not None:
        print("\n".join(analyze_e4d(e4d)))
    else:
        print("E4d CSV missing")
    print("\n".join(analyze_collapse()))
    e5 = _load("E5")
    if e5 is not None:
        print("\n".join(analyze_e5(e5)))
    else:
        print("E5 CSV missing")


if __name__ == "__main__":
    main()
