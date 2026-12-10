"""CSV -> TikZ/pgfplots figure bodies.

No image files are ever produced anywhere in this repository: a figure is a .tex
file holding one tikzpicture, generated from experiment CSVs.  The axis style
matches the one already used by the other papers here, so the program's figures
sit beside them without restyling.
"""
from __future__ import annotations

import csv
import os
import re
from typing import Iterable, Sequence

AX = ("tick label style={font=\\scriptsize},label style={font=\\small},"
      "legend style={font=\\scriptsize},grid=both,major grid style={black!12},"
      "minor grid style={black!5}")

EBARS = "error bars/.cd,y dir=both,y explicit"

# The shared palette, identical to the other papers' preambles.
COLORS = ["c1", "c2", "c3", "c4", "c5"]
MARKS = ["*", "square*", "triangle*", "diamond*", "pentagon*"]


def load_csv(path: str) -> list:
    with open(path) as fh:
        return list(csv.DictReader(fh))


def coords(xy: Iterable[Sequence[float]]) -> str:
    """"(x,y) (x,y) ..." for \\addplot coordinates {...}."""
    return " ".join(f"({x:.6g},{y:.6g})" for x, y in xy)


def errbar_coords(xs: Sequence[float], ys: Sequence[float],
                  errs: Sequence[float]) -> str:
    """Symmetric error bars for `\\addplot[...,EBARS] coordinates {...}`."""
    return " ".join(f"({x:.6g},{y:.6g}) +- (0,{e:.6g})"
                    for x, y, e in zip(xs, ys, errs))


def table(rows: Iterable[Sequence[float]], header: Sequence[str]) -> str:
    """An inline pgfplots table, for asymmetric error bars and multi-column data."""
    out = [" ".join(header)]
    for r in rows:
        out.append(" ".join(f"{v:.6g}" for v in r))
    return "\n".join(out)


def write_fig(path: str, body: str) -> str:
    """Write one figure body after checking its environments balance.

    pgfplots failures are invisible to a static LaTeX linter, so the cheap
    structural check happens here, at generation time.
    """
    begins = re.findall(r"\\begin\{([^}]+)\}", body)
    ends = re.findall(r"\\end\{([^}]+)\}", body)
    if sorted(begins) != sorted(ends):
        raise ValueError(f"unbalanced environments in {os.path.basename(path)}: "
                         f"{begins} vs {ends}")
    if "\\includegraphics" in body:
        raise ValueError("figures must be pure TikZ; no image includes")
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w") as fh:
        fh.write(body if body.endswith("\n") else body + "\n")
    print("wrote", os.path.basename(path))
    return path


def axis(kind: str = "axis", *, xlabel: str, ylabel: str, width: str = "0.92\\linewidth",
         height: str = "5.4cm", legend: str = "north west", extra: str = "") -> str:
    """Opening lines of a standard axis; `kind` may be axis, semilogyaxis, loglogaxis."""
    opts = (f"width={width},height={height},{AX},\n xlabel={{{xlabel}}},"
            f"ylabel={{{ylabel}}},legend pos={legend}")
    if extra:
        opts += "," + extra
    return f"\\begin{{tikzpicture}}\n\\begin{{{kind}}}[{opts}]\n"


def close(kind: str = "axis") -> str:
    return f"\\end{{{kind}}}\n\\end{{tikzpicture}}\n"
