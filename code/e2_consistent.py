"""e2_consistent.py -- E2 re-report under ONE consistent correction.

Reviewer question (2026-12-07 simulated review, item 5): the pre-registered
E2 protocol switches the finite-depth correction at the perfect endpoint
(theta=32 corrected with the exact bias_perfect, all other thetas with
bias_random).  For b=2,3 that switch, not the model, produces the
non-monotonicity of the corrected series.  This script re-reports the b=2,3,4
curves under one consistent correction -- bias_random(14) at every theta,
including theta=32 -- so the monotonicity verdict is about the model.

Pure re-analysis of the existing data (data_E2_*.csv and the E1 random
baseline); no new search work.  Writes data/summary_E2_consistent.md.
"""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "common"))
sys.path.insert(0, HERE)
import searchlib as sl  # noqa: E402
import ordering  # noqa: E402
import make_figdata as mf  # noqa: E402


def main():
    rows = mf.load(f"data_E2_{mf.SLUG}.csv")
    if rows is None:
        return
    e1_rows = mf.load(f"data_E1_{mf.SLUG}.csv")
    g = mf.group(rows, ["b", "theta"])
    thetas = sorted({float(r["theta"]) for r in rows})
    out = []
    out.append("# E2 consistent-correction re-report (reviewer item 5)\n")
    out.append("Same data as E2 (depth 14, 100 trees per point).  Every theta is "
               "corrected with bias_random(14), the random-ordering baseline bias "
               "measured on the E1 rows at depth 14 -- one consistent correction, "
               "no switch at the perfect endpoint.  The pre-registered protocol "
               "(switch at theta=32) is unchanged and remains the record of the "
               "pre-registered verdict.\n")
    for b in ("2", "3", "4"):
        Rb = sl.gametree.branching_factor(int(b))
        rr = []
        if b in ("2", "3") and e1_rows is not None:
            rr = [r for r in e1_rows if r["b"] == b and r["depth"] == "14"
                  and r["model"] == "random"]
        if not rr:
            rr = g.get((b, "0.0"), [])
        bias_r = mf.stats(rr)["mean"] - Rb
        bias_p = ordering.perfect_bias(int(b), 14)
        out.append(f"## b = {b}   (bias_random(14) = {bias_r:+.4f}, "
                   f"bias_perfect(14) = {bias_p:+.4f}, gap "
                   f"{bias_r - bias_p:+.4f})\n")
        out.append("| theta | mean exp | se | corrected (consistent bias_random) "
                   "| corrected (pre-registered switch) |")
        out.append("|---|---|---|---|---|")
        vals = {}
        for t in thetas:
            st = mf.stats(g.get((b, repr(t)), []) or g.get((b, f"{t}"), []))
            if st["n"] == 0:
                continue
            corr_c = st["mean"] - bias_r
            corr_p = st["mean"] - (bias_p if t == max(thetas) else bias_r)
            vals[t] = (st, corr_c, corr_p)
            out.append(f"| {t} | {st['mean']:.4f} | {st['se']:.4f} | {corr_c:.4f} "
                       f"| {corr_p:.4f} |")
        seq = [vals[t][1] for t in sorted(vals)]
        mono = all(a >= b - 1e-12 for a, b in zip(seq, seq[1:]))
        viol = [(t, a, b) for t, a, b in
                zip(sorted(vals), seq, seq[1:]) if a < b - 1e-12]
        out.append(f"\nconsistent-correction series monotone non-increasing in "
                   f"theta: {'MET' if mono else 'NOT MET'}"
                   + ("" if mono else f"; violations: {viol}"))
        eL = vals[max(thetas)][1]
        out.append(f"note: under the consistent correction the theta=32 endpoint "
                   f"is {eL:.4f} (offset from sqrt(b)={math.sqrt(int(b)):.4f} by "
                   f"{eL - math.sqrt(int(b)):+.4f}, i.e. the known "
                   f"bias_random - bias_perfect gap), which is why the pre-registered "
                   f"protocol used the exact perfect bias there.\n")
    with open(os.path.join(mf.DATA, "summary_E2_consistent.md"), "w") as fh:
        fh.write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
