"""make_figdata.py -- analysis, figures and passport rows from ../data/*.csv.

Reads the experiment CSVs (E1, E2, E3, E4 plus the exploratory E1x depth
extension, not part of the pre-registered grid), computes the per-point
aggregates (mean, s.d., s.e. of the per-tree exponents), applies the
finite-depth correction, evaluates the pre-registered success criteria
(BRIEF section 4, copied verbatim in STAGE1 section 4), writes the
pure-TikZ figure bodies to ../paper/figdata/, the summary markdown tables
to ../data/summary_E*.md, and the generated passport rows to
../data/passport_rows.md.

Finite-depth correction (fixed before the runs; logged in PASSPORT.md):
  bias_random(b, d) = <N_d^(1/d)>_random-ordering baseline - R_b
      (measured from the E1 random rows for b = 2, 3 and from the E2 theta = 0
       row for b = 4; theta = 0 in the Mallows model is exactly uniform order,
       and the E1 baseline is natural left-to-right order on iid leaves, which
       is the same model in distribution -- the two are cross-checked here)
  bias_perfect(b, d) = km_leaves(b,d)^(1/d) - sqrt(b)   (exact Knuth-Moore
      closed form, no measurement needed)
  corrected(mean at depth d) = mean - bias_random(b, d), EXCEPT at the
  perfect-ordering points (E1 'perfect', E2 theta = 32) where the exact
  bias_perfect is used -- the random bias and the perfect bias differ at
  finite depth (R5 risk in STAGE1; both are reported).
  Cross-check: Richardson extrapolation (1/d model) on the last two depths of
  each E1 series, reported alongside.

Never hand-edit the outputs; if a number changes it changes in the CSVs.
"""
from __future__ import annotations

import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "common"))
sys.path.insert(0, HERE)
import searchlib as sl  # noqa: E402
import ordering  # noqa: E402

DATA = os.path.join(HERE, "..", "data")
FIG = os.path.join(HERE, "..", "paper", "figdata")
SLUG = "alpha-beta-exponent-function"


def load(name):
    p = os.path.join(DATA, name)
    if not os.path.exists(p):
        print(f"WARNING: {name} missing; skipping its analyses", file=sys.stderr)
        return None
    return sl.csvlog.read_csv(p)


def host_of(key):
    m = os.path.join(DATA, "hosts.json")
    if os.path.exists(m):
        with open(m) as fh:
            h = json.load(fh)
        return h.get(key, "unrecorded")
    return "unrecorded"


def richardson_se(se1, d1, se2, d2):
    """Standard error of ordering.richardson(e1, d1, e2, d2) for independent
    per-depth means: L = e2 + d1 (e2 - e1) / (d2 - d1), so
    se(L)^2 = (d2/(d2-d1))^2 se2^2 + (d1/(d2-d1))^2 se1^2."""
    k = d2 - d1
    return math.sqrt((d2 / k) ** 2 * se2 ** 2 + (d1 / k) ** 2 * se1 ** 2)


def ols_slope(x, y):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    xm, ym = x.mean(), y.mean()
    sxx = float(np.sum((x - xm) ** 2))
    s = float(np.sum((x - xm) * (y - ym)) / sxx)
    a = float(ym - s * xm)
    resid = y - (a + s * x)
    se = math.sqrt(float(np.sum(resid ** 2)) / (len(x) - 2)) / math.sqrt(sxx)
    return s, se, a


def group(rows, keys):
    out = {}
    for r in rows:
        k = tuple(r[c] for c in keys)
        out.setdefault(k, []).append(r)
    return out


def stats(rows):
    return ordering.aggregate_exp(rows)


# ===================================================================== E1

def analyze_e1():
    rows = load(f"data_E1_{SLUG}.csv")
    if rows is None:
        return
    g = group(rows, ["b", "depth", "model", "sigma"])
    by_b = {}
    depths = {}
    for (b, d, m, s), rr in g.items():
        st = stats(rr)
        by_b.setdefault(b, {}).setdefault(m, {}).setdefault(s, {})[int(d)] = st
        depths[b] = sorted(set(depths.get(b, [])) | {int(d)})

    out = []
    out.append("# E1 summary -- Theorem 1 (dichotomy): absolute vs scale-relative noise\n")
    out.append("Design: b=2 depths 8-20 (step 2), b=3 depths 8-18 (step 2); "
               "models perfect, random, absolute/scale noise sigma in {0.02, 0.10, 0.50, 2.00}; "
               f"100 trees per point. Per-depth exponent = mean of N_d^(1/d) over trees.\n")
    for b in ("2", "3"):
        Rb = sl.gametree.branching_factor(int(b))
        out.append(f"## b = {b}   (R_b = {Rb:.4f}, sqrt(b) = {math.sqrt(int(b)):.4f})\n")
        out.append("| depth | model | sigma | mean exp | se | corr (random bias) | corr (perfect bias) |")
        out.append("|---|---|---|---|---|---|---|")
        dmax = depths[b][-1]
        for m in ("perfect", "random", "absolute", "scale"):
            for s in ("0.0", "0.02", "0.1", "0.5", "2.0"):
                if m in ("perfect", "random") and s != "0.0":
                    continue
                if m in ("absolute", "scale") and s == "0.0":
                    continue
                for d in sorted(depths[b]):
                    st = by_b[b][m][s].get(d)
                    if st is None:
                        continue
                    bias_r = by_b[b]["random"]["0.0"][d]["mean"] - Rb
                    bias_p = ordering.perfect_bias(int(b), d)
                    corr_r = st["mean"] - bias_r
                    corr_p = st["mean"] - (bias_p if m == "perfect" else bias_r)
                    out.append(f"| {d} | {m} | {s} | {st['mean']:.4f} | {st['se']:.4f} "
                               f"| {corr_r:.4f} | {corr_p:.4f} |")
        # s.e. criterion: consecutive per-depth exponents have s.e. < 0.01
        out.append("\ns.e. of per-depth means (criterion: max < 0.01):\n")
        for m, s in (("absolute", "0.02"), ("scale", "0.02"), ("random", "0.0"),
                     ("perfect", "0.0")):
            ses = [by_b[b][m][s][d]["se"] for d in depths[b] if d in by_b[b][m][s]]
            ok = max(ses) < 0.01
            out.append(f"- {m} sigma={s}: max s.e. = {max(ses):.4f} "
                       f"{'MET' if ok else 'NOT MET'} (< 0.01 required)")
        # Richardson cross-check on the last two depths
        if len(depths[b]) >= 2:
            d1, d2 = depths[b][-2], depths[b][-1]
            out.append(f"\nRichardson extrapolation (1/d model) on depths {d1}, {d2} "
                       f"(cross-check of the bias correction):\n")
            for m, s in (("absolute", "0.02"), ("scale", "0.02"), ("random", "0.0")):
                e1v = by_b[b][m][s][d1]["mean"]
                e2v = by_b[b][m][s][d2]["mean"]
                rse = richardson_se(by_b[b][m][s][d1]["se"], d1, by_b[b][m][s][d2]["se"], d2)
                out.append(f"- {m} sigma={s}: richardson = {ordering.richardson(e1v, d1, e2v, d2):.4f} "
                           f"(s.e. {rse:.4f})")
        # success criterion at sigma = 0.02
        out.append("\n**Success criterion (pre-registered):** at sigma = 0.02 the absolute "
                   "exponents rise with depth toward R_b while the scale-relative ones do not, "
                   "separation exceeding 3 s.d.\n")
        fit_depths = [d for d in depths[b] if d >= 12]
        if len(fit_depths) >= 2:
            ya = [by_b[b]["absolute"]["0.02"][d]["mean"] - (by_b[b]["random"]["0.0"][d]["mean"] - Rb)
                  for d in fit_depths]
            yr = [by_b[b]["scale"]["0.02"][d]["mean"] - (by_b[b]["random"]["0.0"][d]["mean"] - Rb)
                  for d in fit_depths]
            sa, sea, _ = ols_slope(fit_depths, ya)
            sr, ser, _ = ols_slope(fit_depths, yr)
            rising_abs = sa > 3 * sea
            not_rising_rel = sr < 3 * ser
            out.append(f"- absolute: slope of corrected mean = {sa:.5f} (s.e. {sea:.5f}); "
                       f"rising toward R_b: {rising_abs}; corrected d={fit_depths[0]}: "
                       f"{ya[0]:.4f} -> d={fit_depths[-1]}: {ya[-1]:.4f} (R_b = {Rb:.4f})")
            out.append(f"- scale: slope of corrected mean = {sr:.5f} (s.e. {ser:.5f}); "
                       f"not rising: {not_rising_rel}")
            seps_ok, sep_lines = True, []
            for d in fit_depths:
                a, r = by_b[b]["absolute"]["0.02"][d], by_b[b]["scale"]["0.02"][d]
                diff = a["mean"] - r["mean"]
                comb = math.sqrt(a["se"] ** 2 + r["se"] ** 2)
                ok = diff > 3 * comb
                seps_ok = seps_ok and ok
                sep_lines.append(f"  - d={d}: abs {a['mean']:.4f} - scale {r['mean']:.4f} "
                                 f"= {diff:+.4f} vs 3*combined s.e. = {3 * comb:.4f} "
                                 f"{'OK' if ok else 'FAIL'}")
            out.append("- separation exceeds 3 s.d. at every depth >= 12: "
                       f"{'MET' if seps_ok else 'NOT MET'}\n" + "\n".join(sep_lines))
            verdict = rising_abs and not_rising_rel and seps_ok
        else:
            out.append("- insufficient depths for this check (quick-mode data)")
            verdict = None
        out.append(f"\n**E1 verdict b={b}: "
                   f"{'MET' if verdict else ('NOT MET' if verdict is False else 'n/a (quick data)')}**\n")
    with open(os.path.join(DATA, "summary_E1.md"), "w") as fh:
        fh.write("\n".join(out) + "\n")
    fig_e1("2")
    fig_e1("3")
    # passport rows: every (b, depth, model, sigma) point
    pr = []
    for b in ("2", "3"):
        for d in sorted(depths[b]):
            for m in ("perfect", "random", "absolute", "scale"):
                for s in ("0.0", "0.02", "0.1", "0.5", "2.0"):
                    if m in ("perfect", "random") and s != "0.0":
                        continue
                    if m in ("absolute", "scale") and s == "0.0":
                        continue
                    st = by_b[b][m][s].get(d)
                    if st is None:
                        continue
                    key = "e1b2" if b == "2" else "e1b3"
                    pr.append(ordering.format_passport_row(
                        claim=f"E1 mean per-depth exponent: b={b}, d={d}, "
                              f"model={m}, sigma={s} ({st['n']} trees)",
                        theory="Thm 1",
                        run=f"`run_experiments.py --only {key}` ({host_of(key)})",
                        datafile=f"`data/data_E1_{SLUG}.csv` (b,depth,model,sigma,leaves,exp)",
                        fig="`figdata/fig_e1.tex`" if b == "2" else "`figdata/fig_e1b.tex`",
                        value=f"{st['mean']:.4f} +- {st['se']:.4f} (s.e.)"))
    write_passport(pr, "E1")
    print("E1 done")


# ===================================================================== E1x
# Exploratory depth extension (NOT pre-registered; see the module note in
# run_experiments.py and RESULTS.md).  Question: does the E1 crossover
# between the absolute and scale series at sigma=0.02 complete beyond d=20,
# as E3's geometric spread-decay rate (0.8075 per ply at b=2) predicts?
# The bias_random used here is measured from E1x's OWN random rows at each
# new depth (independent of the pre-registered E1 grid).

def analyze_e1x():
    rows = load(f"data_E1x_{SLUG}.csv")
    if rows is None:
        return
    e1 = load(f"data_E1_{SLUG}.csv")
    g = group(rows, ["b", "depth", "model", "sigma"])
    Rb = sl.gametree.branching_factor(2)
    depths = sorted({int(r["depth"]) for r in rows})

    out = []
    out.append("# E1x summary -- exploratory depth extension (b=2, d=22/24/26)\n")
    out.append("NOT part of the pre-registered grid (BRIEF section 4 / STAGE1 section 4): "
               "run 2026-12-06 after the E1 verdict (rerun 2026-12-08 with the v2 BLAKE2b "
               "draw stream), to test whether the E1 crossover "
               "between the absolute and scale series (sigma=0.02) completes beyond d=20, "
               "as E3's spread-decay rate 0.8075 per ply predicts.  Random-baseline "
               "bias measured from E1x's own random rows at each depth; perfect bias "
               "is the exact Knuth-Moore closed form.\n")
    out.append(f"R_2 = {Rb:.4f}, sqrt(2) = {math.sqrt(2):.4f}\n")
    out.append("| depth | model | sigma | mean exp | se | corr (random bias) | corr (perfect bias) |")
    out.append("|---|---|---|---|---|---|---|")
    for d in depths:
        for m, s in (("absolute", "0.02"), ("scale", "0.02"), ("random", "0.0")):
            st = stats(g[( "2", str(d), m, s)])
            bias_r = stats(g[("2", str(d), "random", "0.0")])["mean"] - Rb
            bias_p = ordering.perfect_bias(2, d)
            out.append(f"| {d} | {m} | {s} | {st['mean']:.4f} | {st['se']:.4f} "
                       f"| {st['mean'] - bias_r:.4f} | {st['mean'] - bias_p:.4f} |")

    # combined E1 (d=8..20, pre-registered) + E1x (d=22..26) series
    out.append("\n## Combined series (E1 d=8-20 + E1x d=22-26, sigma=0.02, corrected)\n")
    out.append("| depth | absolute (corr) | scale (corr) | random (corr) | abs - scale (raw) |")
    out.append("|---|---|---|---|---|")
    comb = {}
    src = {}
    if e1 is not None:
        for r in e1:
            if r["b"] == "2":
                src[int(r["depth"])] = "E1"
    for r in rows:
        src[int(r["depth"])] = "E1x"
    allrows = (e1 if e1 is not None else []) + rows
    for d in sorted(src):
        rr = {"absolute": [], "scale": [], "random": []}
        for r in allrows:
            if r["b"] != "2" or int(r["depth"]) != d:
                continue
            if (r["model"], r["sigma"]) in (("absolute", "0.02"),
                                            ("scale", "0.02"), ("random", "0.0")):
                rr[r["model"]].append(r)
        if not rr["random"]:
            continue
        bias_r = stats(rr["random"])["mean"] - Rb
        a, s2, rnd = stats(rr["absolute"]), stats(rr["scale"]), stats(rr["random"])
        comb[d] = (a["mean"] - bias_r, s2["mean"] - bias_r, rnd["mean"] - bias_r,
                   a["mean"] - s2["mean"], src[d])
        out.append(f"| {d} ({src[d]}) | {a['mean'] - bias_r:.4f} | {s2['mean'] - bias_r:.4f} "
                   f"| {rnd['mean'] - bias_r:.4f} | {a['mean'] - s2['mean']:+.4f} |")

    fit_depths = [d for d in sorted(comb) if d >= 12]
    if len(fit_depths) >= 3:
        ya = [comb[d][0] for d in fit_depths]
        ys = [comb[d][1] for d in fit_depths]
        sa, sea, _ = ols_slope(fit_depths, ya)
        sr, ser, _ = ols_slope(fit_depths, ys)
        out.append(f"\nOLS slope of the corrected series over d={fit_depths[0]}-{fit_depths[-1]} "
                   f"({len(fit_depths)} points, E1 d>=12 + E1x):\n")
        out.append(f"- absolute: slope {sa:+.5f} +- {sea:.5f} per ply; corrected "
                   f"d={fit_depths[0]}: {ya[0]:.4f} -> d={fit_depths[-1]}: {ya[-1]:.4f} "
                   f"(R_2 = {Rb:.4f})")
        out.append(f"- scale: slope {sr:+.5f} +- {ser:.5f} per ply; corrected "
                   f"d={fit_depths[0]}: {ys[0]:.4f} -> d={fit_depths[-1]}: {ys[-1]:.4f} "
                   f"(sqrt(2) = {math.sqrt(2):.4f})")
    for d in depths:
        a, s2 = comb[d][0], comb[d][1]
        combse = math.sqrt(stats(g[("2", str(d), "absolute", "0.02")])["se"] ** 2 +
                           stats(g[("2", str(d), "scale", "0.02")])["se"] ** 2)
        diff = a - s2
        out.append(f"- separation at d={d}: abs - scale = {diff:+.4f} vs "
                   f"3*combined s.e. = {3 * combse:.4f} "
                   f"{'OK' if diff > 3 * combse else 'FAIL'}")
    if len(depths) >= 2:
        d1, d2 = depths[-2], depths[-1]
        for m, s in (("absolute", "0.02"), ("scale", "0.02"), ("random", "0.0")):
            st1, st2 = stats(g[("2", str(d1), m, s)]), stats(g[("2", str(d2), m, s)])
            e1v, e2v = st1["mean"], st2["mean"]
            rse = richardson_se(st1["se"], d1, st2["se"], d2)
            out.append(f"- Richardson (1/d) on d={d1},{d2}, {m} sigma={s}: "
                       f"{ordering.richardson(e1v, d1, e2v, d2):.4f} (s.e. {rse:.4f})")
    with open(os.path.join(DATA, "summary_E1x.md"), "w") as fh:
        fh.write("\n".join(out) + "\n")
    fig_e1x()
    pr = []
    for d in depths:
        for m, s in (("absolute", "0.02"), ("scale", "0.02"), ("random", "0.0")):
            st = stats(g[("2", str(d), m, s)])
            pr.append(ordering.format_passport_row(
                claim=f"E1x mean per-depth exponent (exploratory): b=2, d={d}, "
                      f"model={m}, sigma={s} ({st['n']} trees)",
                theory="Thm 1 (exploratory follow-up)",
                run=f"`run_experiments.py --only e1x` ({host_of('e1x')})",
                datafile=f"`data/data_E1x_{SLUG}.csv` (b,depth,model,sigma,leaves,exp)",
                fig="`figdata/fig_e1x.tex`",
                value=f"{st['mean']:.4f} +- {st['se']:.4f} (s.e.)"))
    write_passport(pr, "E1x")
    print("E1x done")


def fig_e1x():
    rows = load(f"data_E1x_{SLUG}.csv")
    if rows is None:
        return
    e1 = load(f"data_E1_{SLUG}.csv")
    Rb = sl.gametree.branching_factor(2)
    body = sl.tikz.axis(
        xlabel="depth $d$", ylabel="per-depth exponent $N_d^{1/d}$ (mean over 100 trees)",
        # The series fill the whole plot area, so the legend goes below the axis.
        extra="xtick={8,10,12,14,16,18,20,22,24,26},"
              "legend style={at={(0.5,-0.3)},anchor=north},legend columns=2")
    body += (f"\\addplot[no marks, dashed, black!60] coordinates "
             f"{{(7,{Rb:.4f}) (27,{Rb:.4f})}};\n"
             f"\\addlegendentry{{$R_{{2}}$ (random limit)}}\n")
    body += (f"\\addplot[no marks, dotted, black!60] coordinates "
             f"{{(7,{math.sqrt(2):.4f}) (27,{math.sqrt(2):.4f})}};\n"
             f"\\addlegendentry{{perfect limit $\\sqrt{{2}}$}}\n")
    body += ("\\draw[black!30,thin,dashed] (axis cs:21,0) -- (axis cs:21,2.1) "
             "node[above,rotate=90,black!50] {exploratory};\n")
    series = [("absolute", "0.02", "c1", "*"),
              ("scale", "0.02", "c2", "square*"),
              ("random", "0.0", "c3", "triangle*")]
    for m, s, col, mark in series:
        for part, rows_, dmax in (("E1", e1, 20), ("E1x", rows, 26)):
            if rows_ is None:
                continue
            g = group([r for r in rows_ if r["b"] == "2" and int(r["depth"]) <= dmax],
                      ["depth", "model", "sigma"])
            xs, ys, es = [], [], []
            for d in sorted({int(dd) for (dd, mm, ss) in g
                             if mm == m and ss == s and int(dd) > (0 if part == "E1" else 20)}):
                st = stats(g[(str(d), m, s)])
                xs.append(d)
                ys.append(st["mean"])
                es.append(st["se"])
            if not xs:
                continue
            style = f"{col},thick,mark={mark},mark size=1.2pt,{sl.tikz.EBARS}"
            if part == "E1x":
                style = f"{col},thick,dashed,mark={mark},mark size=1.2pt,{sl.tikz.EBARS}"
            body += (f"\\addplot[{style}] coordinates "
                     f"{{{sl.tikz.errbar_coords(xs, ys, es)}}};\n"
                     f"\\addlegendentry{{{'absolute' if m == 'absolute' else m} noise"
                     + (f", $\\sigma$={s}" if m in ("absolute", "scale") else "")
                     + f" ({part})}}\n")
    body += sl.tikz.close()
    sl.tikz.write_fig(os.path.join(FIG, "fig_e1x.tex"), body)


def fig_e1(b):
    rows = load(f"data_E1_{SLUG}.csv")
    if rows is None:
        return
    g = group([r for r in rows if r["b"] == b], ["depth", "model", "sigma"])
    series = [
        ("absolute", "0.02", "c1", "*"),
        ("scale", "0.02", "c2", "square*"),
        ("random", "0.0", "c3", "triangle*"),
        ("perfect", "0.0", "c4", "diamond*"),
    ]
    body = sl.tikz.axis(
        xlabel="depth $d$", ylabel="per-depth exponent $N_d^{1/d}$ (mean over 100 trees)",
        # The series fill the whole plot area, so the legend goes below the axis.
        extra="xtick={8,10,12,14,16,18,20},"
              "legend style={at={(0.5,-0.3)},anchor=north},legend columns=3")
    Rb = sl.gametree.branching_factor(int(b))
    body += (f"\\addplot[no marks, dashed, black!60] coordinates "
             f"{{(7,{Rb:.4f}) (21,{Rb:.4f})}};\n"
             f"\\addlegendentry{{$R_{{{b}}}$ (random limit)}}\n")
    body += (f"\\addplot[no marks, dotted, black!60] coordinates "
             f"{{(7,{math.sqrt(int(b)):.4f}) (21,{math.sqrt(int(b)):.4f})}};\n"
             f"\\addlegendentry{{perfect limit $\\sqrt{{{b}}}$}}\n")
    for m, s, col, mark in series:
        xs, ys, es = [], [], []
        for d in sorted({int(dd) for (dd, mm, ss) in g if mm == m and ss == s}):
            st = stats(g[(str(d), m, s)])
            xs.append(d)
            ys.append(st["mean"])
            es.append(st["se"])
        body += (f"\\addplot[{col},thick,mark={mark},mark size=1.2pt,{sl.tikz.EBARS}] coordinates "
                 f"{{{sl.tikz.errbar_coords(xs, ys, es)}}};\n"
                 f"\\addlegendentry{{{'absolute' if m == 'absolute' else m} noise"
                 + (f", $\\sigma$={s}" if m in ("absolute", "scale") else "") + "}\n")  # plain str: one brace
    body += sl.tikz.close()
    sl.tikz.write_fig(os.path.join(FIG, f"fig_e1{'b' if b == '3' else ''}.tex"), body)


# ===================================================================== E2

def analyze_e2(e1_rows):
    rows = load(f"data_E2_{SLUG}.csv")
    if rows is None:
        return
    g = group(rows, ["b", "theta"])
    out = []
    out.append("# E2 summary -- Theorem 2 (Mallows interpolation)\n")
    out.append("Design: Mallows theta in [0, 0.25, 0.5, 1, 2, 4, 8, 32] "
               "(0 = uniform endpoint, 32 = large-theta endpoint; standard "
               "parameterisation exp(-theta*d_K)), depth 14, 100 trees per point.\n")
    out.append("Finite-depth correction: theta=0 corrected with bias_random(14) "
               "(E1 random baseline, independent of E2); theta=32 corrected with the "
               "exact Knuth-Moore bias_perfect(14); interior thetas corrected with "
               "bias_random(14) (documented approximation).\n")
    thetas = sorted({float(r["theta"]) for r in rows})
    for b in ("2", "3", "4"):
        Rb = sl.gametree.branching_factor(int(b))
        rr = []
        if b in ("2", "3") and e1_rows is not None:
            rr = [r for r in e1_rows if r["b"] == b and r["depth"] == "14"
                  and r["model"] == "random"]
        if not rr:
            rr = g.get((b, "0.0"), [])  # fallback: E2's own theta=0 rows
        bias_r = stats(rr)["mean"] - Rb
        bias_r_se = stats(rr)["se"]
        bias_p = ordering.perfect_bias(int(b), 14)
        out.append(f"## b = {b}   (R_b = {Rb:.4f}, sqrt(b) = {math.sqrt(int(b)):.4f}, "
                   f"bias_random(14) = {bias_r:+.4f} +- {bias_r_se:.4f}, "
                   f"bias_perfect(14) = {bias_p:+.4f})\n")
        out.append("| theta | mean exp | se | corrected |")
        out.append("|---|---|---|---|")
        vals = {}
        for t in thetas:
            st = stats(g.get((b, repr(t)), []) or g.get((b, f"{t}"), []))
            if st["n"] == 0:
                continue
            if t == 0.0:
                corr = st["mean"] - bias_r
            elif t == max(thetas):
                corr = st["mean"] - bias_p
            else:
                corr = st["mean"] - bias_r
            vals[t] = (st, corr)
            out.append(f"| {t} | {st['mean']:.4f} | {st['se']:.4f} | {corr:.4f} |")
        corr_seq = [vals[t][1] for t in sorted(vals)]
        mono = all(a >= b - 1e-12 for a, b in zip(corr_seq, corr_seq[1:]))
        viol = [(t, a, b) for t, a, b in
                zip(sorted(vals), corr_seq, corr_seq[1:]) if a < b - 1e-12]
        out.append(f"\nmonotone non-increasing in theta (corrected): "
                   f"{'MET' if mono else 'NOT MET'}"
                   + ("" if mono else f"; violations: {viol}"))
        e0 = vals[0.0][1]
        eL = vals[max(thetas)][1]
        ok0 = abs(e0 - Rb) / Rb < 0.02
        okL = abs(eL - math.sqrt(int(b))) / math.sqrt(int(b)) < 0.02
        out.append(f"endpoint theta=0: corrected {e0:.4f} vs R_b = {Rb:.4f} "
                   f"({(e0 - Rb) / Rb * 100:+.2f}%) {'MET' if ok0 else 'NOT MET'} (< 2%)")
        out.append(f"endpoint theta={max(thetas)}: corrected {eL:.4f} vs sqrt(b) = "
                   f"{math.sqrt(int(b)):.4f} ({(eL - math.sqrt(int(b))) / math.sqrt(int(b)) * 100:+.2f}%) "
                   f"{'MET' if okL else 'NOT MET'} (< 2%)")
        out.append(f"\n**E2 verdict b={b}: {'MET' if mono and ok0 and okL else 'NOT MET'}**\n")
    with open(os.path.join(DATA, "summary_E2.md"), "w") as fh:
        fh.write("\n".join(out) + "\n")
    fig_e2()
    pr = []
    for b in ("2", "3", "4"):
        for t in thetas:
            rr = g.get((b, repr(t)), []) or g.get((b, f"{t}"), [])
            st = stats(rr)
            if st["n"] == 0:
                continue
            key = "e2b23" if b in ("2", "3") else "e2b4"
            pr.append(ordering.format_passport_row(
                claim=f"E2 mean exponent: b={b}, theta={t} ({st['n']} trees, depth 14)",
                theory="Thm 2",
                run=f"`run_experiments.py --only {key}` ({host_of(key)})",
                datafile=f"`data/data_E2_{SLUG}.csv` (b,theta,leaves,exp)",
                fig="`figdata/fig_e2.tex`",
                value=f"{st['mean']:.4f} +- {st['se']:.4f} (s.e.)"))
    write_passport(pr, "E2")
    print("E2 done")


def fig_e2():
    rows = load(f"data_E2_{SLUG}.csv")
    if rows is None:
        return
    e1_rows = load(f"data_E1_{SLUG}.csv")
    g = group(rows, ["b", "theta"])
    thetas = sorted({float(r["theta"]) for r in rows})
    body = sl.tikz.axis(
        xlabel="Mallows theta (0 = uniform, large = perfect)",
        ylabel="corrected exponent",
        extra="xtick={0,0.25,0.5,1,2,4,8,32},xticklabel style={/pgf/number format/precision=2}")
    cols = {"2": "c1", "3": "c2", "4": "c3"}
    depth = int({int(r["depth"]) for r in rows}.pop())
    for b in ("2", "3", "4"):
        Rb = sl.gametree.branching_factor(int(b))
        rr = []
        if b in ("2", "3") and e1_rows is not None:
            rr = [r for r in e1_rows if r["b"] == b and r["depth"] == str(depth)
                  and r["model"] == "random"]
        if not rr:
            rr = g.get((b, "0.0"), [])
        bias_r = stats(rr)["mean"] - Rb
        bias_p = ordering.perfect_bias(int(b), depth)
        xs, ys, es = [], [], []
        for t in thetas:
            rr = g.get((b, repr(t)), []) or g.get((b, f"{t}"), [])
            st = stats(rr)
            if st["n"] == 0:
                continue
            corr = st["mean"] - (bias_p if t == max(thetas) else bias_r)
            xs.append(t)
            ys.append(corr)
            es.append(st["se"])
        body += (f"\\addplot[{cols[b]},thick,mark=*,mark size=1.2pt,{sl.tikz.EBARS}] coordinates "
                 f"{{{sl.tikz.errbar_coords(xs, ys, es)}}};\n"
                 f"\\addlegendentry{{b = {b} (corrected)}}\n")
        body += (f"\\addplot[{cols[b]},no marks,dashed,opacity=0.5] coordinates "
                 f"{{(0,{Rb:.4f}) (34,{Rb:.4f})}};\n"
                 f"\\addplot[{cols[b]},no marks,dotted,opacity=0.5] coordinates "
                 f"{{(0,{math.sqrt(int(b)):.4f}) (34,{math.sqrt(int(b)):.4f})}};\n")
    body += "\\addlegendentry{$R_b$ (dashed) / $\\sqrt{b}$ (dotted) per b}\n"
    body += sl.tikz.close()
    sl.tikz.write_fig(os.path.join(FIG, "fig_e2.tex"), body)


# ===================================================================== E3

def analyze_e3():
    rows = load(f"data_E3_{SLUG}.csv")
    if rows is None:
        return
    g = group(rows, ["b", "height"])
    out = []
    out.append("# E3 summary -- value spread vs height above the leaves\n")
    out.append("Design: b=2 (d=16), b=3 (d=14), b=4 (d=12); 32 trees per b; "
               "per level: std of the level's node values. Fit: log(std_h) = a + r*h "
               "over h = 1..d-1 (h=0, the leaf level, is the anchor, excluded from the fit).\n")
    fits = {}
    for b in ("2", "3", "4"):
        heights = sorted({int(r["height"]) for r in rows if r["b"] == b and int(r["height"]) >= 1})
        out.append(f"## b = {b}\n")
        out.append("| height | mean std | se |")
        out.append("|---|---|---|")
        for h in heights:
            rr = [r for r in g[(b, str(h))] ]
            v = np.array([float(r["std"]) for r in rr])
            out.append(f"| {h} | {v.mean():.4f} | {v.std(ddof=1) / math.sqrt(v.size):.4f} |")
        hs = [h for h in heights]
        ms = [float(np.mean([float(r["std"]) for r in g[(b, str(h))]])) for h in hs]
        fit = ordering.fit_loglinear(hs, ms)
        fits[b] = (hs, ms, fit)
        ok = fit["rate_ci_lo"] > 0 and fit["rate_ci_hi"] < 1
        out.append(f"\nlog-linear fit: rate = {fit['rate']:.4f} per ply, "
                   f"95% c.i. [{fit['rate_ci_lo']:.4f}, {fit['rate_ci_hi']:.4f}] "
                   f"(slope {fit['slope']:.4f} +- {fit['slope_se']:.4f})\n")
        out.append(f"**E3 verdict b={b}: {'MET' if ok else 'NOT MET'}** "
                   "(geometric decay: c.i. inside (0, 1))\n")
    with open(os.path.join(DATA, "summary_E3.md"), "w") as fh:
        fh.write("\n".join(out) + "\n")
    fig_e3(fits)
    pr = []
    for b in ("2", "3", "4"):
        hs, ms, fit = fits[b]
        pr.append(ordering.format_passport_row(
            claim=f"E3 spread decay rate, b={b}: {fit['rate']:.4f} per ply "
                  f"(95% c.i. {fit['rate_ci_lo']:.4f}..{fit['rate_ci_hi']:.4f})",
            theory="Thm 1 mechanism",
            run=f"`run_experiments.py --only e3` ({host_of('e3')})",
            datafile=f"`data/data_E3_{SLUG}.csv` (b,height,std)",
            fig="`figdata/fig_e3.tex`",
            value=f"rate {fit['rate']:.4f} [{fit['rate_ci_lo']:.4f}, {fit['rate_ci_hi']:.4f}]"))
    write_passport(pr, "E3")
    print("E3 done")


def fig_e3(fits):
    body = sl.tikz.axis(
        kind="semilogyaxis",
        xlabel="height above the leaves $h$", ylabel="std of level values",
        legend="south west")
    cols = {"2": "c1", "3": "c2", "4": "c3"}
    for b in ("2", "3", "4"):
        hs, ms, fit = fits[b]
        body += (f"\\addplot[{cols[b]},mark=*,mark size=1.2pt] coordinates "
                 f"{{{sl.tikz.coords(zip(hs, ms))}}};\n")
        h0, h1 = hs[0], hs[-1]
        a = fit["slope"] * 0 + (math.log(ms[0]) - fit["slope"] * hs[0])
        body += (f"\\addplot[{cols[b]},no marks,thick] coordinates "
                 f"{{({h0},{math.exp(a + fit['slope'] * h0):.4f}) "
                 f"({h1},{math.exp(a + fit['slope'] * h1):.4f})}};\n")
        body += f"\\addlegendentry{{b = {b}, rate = {fit['rate']:.3f}/ply}}\n"
    body += sl.tikz.close("semilogyaxis")
    sl.tikz.write_fig(os.path.join(FIG, "fig_e3.tex"), body)


# ===================================================================== E4

def analyze_e4(e1_rows):
    rows = load(f"data_E4_{SLUG}.csv")
    if rows is None:
        return
    g = group(rows, ["eps", "p"])
    b = "2"
    Rb = sl.gametree.branching_factor(2)
    d = int(rows[0]["depth"])
    rand = None
    if e1_rows is not None:
        rr = [r for r in e1_rows if r["b"] == b and r["depth"] == str(d) and r["model"] == "random"]
        if rr:
            rand = stats(rr)
    eps = sorted({float(r["eps"]) for r in rows})
    ps = sorted({float(r["p"]) for r in rows})
    out = []
    out.append("# E4 summary -- Theorem 3 (safeguarded ordering advice)\n")
    out.append("Rerun 2026-12-08 with the v2 BLAKE2b draw stream (ordering.py); the v1 crc32 results are archived in data/archive_crc32_v1/ and are invalid for the stated model.\n")
    out.append(f"Design: b=2, depth {d}; safeguarded scheme mixing advice with random "
               f"order at rate eps, advice corrupted (worst order) with probability p; "
               f"64 trees per point. Predicted curve (stated in ordering.py before the run): "
               "P1 consistency R(0,0)=sqrt(b); P2 nullification R(1,p)=R_b for all p; "
               "P3 monotone non-decreasing in eps; P4 robustness bound "
               "R(eps,p) <= (1-eps)R(0,p) + eps*R_b.\n")
    out.append("| eps | p | mean exp | se |")
    out.append("|---|---|---|---|")
    M = {}
    for e in eps:
        for p in ps:
            st = stats(g[(repr(e), repr(p))])
            M[(e, p)] = st
            out.append(f"| {e} | {p} | {st['mean']:.4f} | {st['se']:.4f} |")
    km = ordering.km_leaves(2, d)**(1.0 / d)
    p1_ok = abs(M[(0.0, 0.0)]["mean"] - km) < 1e-9
    out.append(f"\nP1 consistency: R(0,0) = {M[(0.0, 0.0)]['mean']:.4f} vs exact Knuth-Moore "
               f"{km:.4f} (deterministic point): {'MET' if p1_ok else 'NOT MET'}; "
               f"corrected by bias_perfect({d}) = {ordering.perfect_bias(2, d):+.4f} -> "
               f"{M[(0.0, 0.0)]['mean'] - ordering.perfect_bias(2, d):.4f} "
               f"(sqrt(2) = {math.sqrt(2):.4f})")
    p2_lines, p2_ok = [], True
    have_eps1 = (1.0, 0.0) in M
    if have_eps1 and rand is None:
        p2_ok = None
        p2_lines.append("  - no E1 random baseline in this data; P2 not checked")
    elif have_eps1:
        for p in ps:
            st = M[(1.0, p)]
            comb = math.sqrt(st["se"]**2 + rand["se"]**2)
            ok = abs(st["mean"] - rand["mean"]) < 4 * comb
            p2_ok = p2_ok and ok
            p2_lines.append(f"  - p={p}: R(1,p) = {st['mean']:.4f} vs random baseline "
                            f"{rand['mean']:.4f} (4*combined s.e. = {4*comb:.4f}) "
                            f"{'OK' if ok else 'FAIL'}")
    else:
        p2_ok = None
        p2_lines.append("  - no eps=1 rows in this data (quick mode); P2 not checked")
    out.append(f"P2 nullification (R(1,p) = R_b for all p, vs E1 random baseline): "
               f"{'MET' if p2_ok else ('NOT MET' if p2_ok is False else 'no baseline')}")
    out.extend(p2_lines)
    p3_lines, p3_ok = [], True
    for p in ps:
        seq = [M[(e, p)]["mean"] for e in eps]
        viol = [(e, a, c) for e, a, c in zip(eps[:-1], seq, seq[1:]) if c < a - 1e-9]
        # allow violations within the combined s.e.
        viol_sig = [(e, a, c) for e, a, c in viol
                    if c < a - (M[(e, p)]["se"] + M[(eps[eps.index(e) + 1], p)]["se"])]
        p3_ok = p3_ok and not viol_sig
        p3_lines.append(f"  - p={p}: {'monotone' if not viol else 'violations ' + str(viol)}"
                        f"{' (all within s.e.)' if viol and not viol_sig else ''}")
    out.append(f"P3 monotone in eps: {'MET' if p3_ok else 'NOT MET'}")
    out.extend(p3_lines)
    p4_lines, p4_ok = [], True
    for e in eps:
        for p in ps:
            if e in (0.0, 1.0):
                continue
            st = M[(e, p)]
            base = (1 - e) * M[(0.0, p)]["mean"] + e * (rand["mean"] if rand else Rb)
            tol = 2 * st["se"] + 0.005
            ok = st["mean"] <= base + tol
            p4_ok = p4_ok and ok
            p4_lines.append(f"  - eps={e}, p={p}: R = {st['mean']:.4f} <= bound {base:.4f}"
                            f" (+tol {tol:.4f}) {'OK' if ok else 'FAIL'}")
    out.append(f"P4 robustness bound: {'MET' if p4_ok else 'NOT MET'}")
    out.extend(p4_lines)
    verdict = p1_ok and p2_ok is True and p3_ok and p4_ok
    if p2_ok is None:
        verdict_txt = "NOT MET (P2 not checked in this data)"
    else:
        verdict_txt = "MET" if verdict else "NOT MET"
    out.append(f"\n**E4 verdict: {verdict_txt}** "
               "(reported whether or not met; the p-dependence is data, not predicted)\n")
    with open(os.path.join(DATA, "summary_E4.md"), "w") as fh:
        fh.write("\n".join(out) + "\n")
    fig_e4(eps, ps, M, rand)
    pr = []
    for e in eps:
        for p in ps:
            st = M[(e, p)]
            pr.append(ordering.format_passport_row(
                claim=f"E4 mean exponent: b=2, eps={e}, p={p} ({st['n']} trees, depth {d})",
                theory="Thm 3",
                run=f"`run_experiments.py --only e4` ({host_of('e4')})",
                datafile=f"`data/data_E4_{SLUG}.csv` (b,eps,p,leaves,exp)",
                fig="`figdata/fig_e4.tex`",
                value=f"{st['mean']:.4f} +- {st['se']:.4f} (s.e.)"))
    write_passport(pr, "E4")
    print("E4 done")


def fig_e4(eps, ps, M, rand):
    body = sl.tikz.axis(xlabel="mixing rate $\\varepsilon$", ylabel="exponent $N_d^{1/d}$")
    cols = ["c1", "c2", "c3", "c4", "c5"]
    for i, p in enumerate(ps):
        xs = eps
        ys = [M[(e, p)]["mean"] for e in eps]
        body += (f"\\addplot[{cols[i]},thick,mark=*,mark size=1.2pt] coordinates "
                 f"{{{sl.tikz.coords(zip(xs, ys))}}};\n"
                 f"\\addlegendentry{{p = {p}}}\n")
        if rand is not None:
            bs = [(1 - e) * M[(0.0, p)]["mean"] + e * rand["mean"] for e in eps]  # v1 capped at 1.0 (plot bug)
            body += (f"\\addplot[{cols[i]},no marks,thin,dashed,opacity=0.6] coordinates "
                     f"{{{sl.tikz.coords(zip(xs, bs))}}};\n")
    body += "\\addlegendentry{P4 bound (dashed)}\n"
    body += sl.tikz.close()
    sl.tikz.write_fig(os.path.join(FIG, "fig_e4.tex"), body)


# --------------------------------------------------------------------- passport

def write_passport(rows, label):
    os.makedirs(DATA, exist_ok=True)
    with open(os.path.join(DATA, "passport_rows.md"), "a") as fh:
        fh.write(f"\n<!-- generated by make_figdata.py: {label} -->\n")
        for r in rows:
            fh.write(r + "\n")
    print(f"wrote {len(rows)} passport rows for {label} (data/passport_rows.md, append mode)")


if __name__ == "__main__":
    os.makedirs(FIG, exist_ok=True)
    p = os.path.join(DATA, "passport_rows.md")
    if os.path.exists(p):
        os.remove(p)  # regenerate from scratch on every run
    e1_rows = load(f"data_E1_{SLUG}.csv")
    analyze_e1()
    analyze_e1x()
    analyze_e2(e1_rows)
    analyze_e3()
    analyze_e4(e1_rows)
    print("make_figdata: done")
