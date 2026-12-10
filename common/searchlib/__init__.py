"""searchlib -- shared experiment primitives for the Pearl heuristics program.

Six modules, each justified by reuse across many projects (see ../../CATALOG.md):

    graphs      problem generators (uniform tree, grid, random digraph) + exact h*
    heuristics  deterministic error injection on top of an exact h*
    bestfirst   A* / WA* / GBFS / IDA* with expansion and reopening instrumentation
    gametree    random game trees + minimax, alpha-beta, SSS*, SCOUT, backup rules
    csvlog      parameter-derived seeds, CSV writing, environment capture
    tikz        CSV -> TikZ/pgfplots figure bodies (no image files, ever)

Everything is pure NumPy/stdlib, CPU-only and deterministic given a seed.
"""
from __future__ import annotations

from . import bestfirst, csvlog, gametree, graphs, heuristics, tikz

__all__ = ["graphs", "heuristics", "bestfirst", "gametree", "csvlog", "tikz"]
__version__ = "0.1.2"
