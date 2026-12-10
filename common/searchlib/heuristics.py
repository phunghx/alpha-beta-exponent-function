"""Deterministic heuristic transforms built on top of an exact h*.

Every function here returns a *field*: a fixed function of the node, materialised
once from a seed, never re-drawn per visit.  That is what keeps the experiments in
this program deterministic and what keeps them out of the i.i.d.-per-node
probabilistic model analysed elsewhere in this repository (see ../../EXCLUSION.md).
"""
from __future__ import annotations

import zlib
from typing import Callable, Dict, Sequence

import numpy as np

Node = object
Heur = Callable[[Node], float]


def exact(hstar: Dict[Node, float]) -> Heur:
    """h = h*: the perfectly informed heuristic."""
    return lambda n: hstar.get(n, float("inf"))


def blind() -> Heur:
    """h = 0: A* degenerates to Dijkstra."""
    return lambda n: 0.0


def scaled(h: Heur, factor: float) -> Heur:
    """h -> factor * h.  Admissible for factor <= 1 when h is admissible."""
    return lambda n: factor * h(n)


def _unit_field(nodes: Sequence[Node], seed: int) -> Dict[Node, float]:
    """A fixed pseudo-random value in [0,1) per node, derived from the seed.

    Keyed by a stable hash of repr(node) so that the field does not depend on
    iteration order and reproduces exactly across runs and machines.
    """
    field = {}
    for n in nodes:
        digest = zlib.crc32(repr(n).encode()) ^ (seed & 0xFFFFFFFF)
        field[n] = (digest % 1000003) / 1000003.0
    return field


def additive_error(hstar: Dict[Node, float], delta: float, nodes: Sequence[Node],
                   seed: int, sign: str = "under") -> Heur:
    """Bounded additive error: |h - h*| <= delta, as a fixed field.

    sign="under" keeps the heuristic admissible (h = h* - u*delta, u in [0,1)),
    "over" makes it inadmissible by at most delta, "both" spans [-delta, delta].
    """
    u = _unit_field(nodes, seed)
    if sign == "under":
        off = {n: -delta * v for n, v in u.items()}
    elif sign == "over":
        off = {n: delta * v for n, v in u.items()}
    elif sign == "both":
        off = {n: delta * (2 * v - 1) for n, v in u.items()}
    else:
        raise ValueError("sign must be 'under', 'over' or 'both'")

    def h(n):
        base = hstar.get(n, float("inf"))
        if base == float("inf"):
            return base
        return max(0.0, base + off.get(n, 0.0))

    return h


def relative_error(hstar: Dict[Node, float], eps: float, nodes: Sequence[Node],
                   seed: int) -> Heur:
    """Proportional (Pearl's "relative") error: h = h* * (1 - eps*u), u in [0,1)."""
    u = _unit_field(nodes, seed)

    def h(n):
        base = hstar.get(n, float("inf"))
        if base == float("inf"):
            return base
        return max(0.0, base * (1.0 - eps * u.get(n, 0.0)))

    return h


def class_error(hstar: Dict[Node, float], phi: Callable[[float], float],
                nodes: Sequence[Node], seed: int) -> Heur:
    """Pearl's error *classes*: error magnitude phi(h*) at distance h*.

    phi = const gives the constant class, phi = log the logarithmic class and
    phi = identity the proportional class.  Always admissible (errors subtract).
    """
    u = _unit_field(nodes, seed)

    def h(n):
        base = hstar.get(n, float("inf"))
        if base == float("inf"):
            return base
        return max(0.0, base - phi(base) * u.get(n, 0.0))

    return h


def quantile_profile(hstar: Dict[Node, float], nodes: Sequence[Node],
                     tail_index: float, scale: float, seed: int) -> Heur:
    """A deterministic heavy-tailed error *profile*.

    Nodes are ranked by their unit field value and the rank is pushed through the
    Pareto(tail_index) quantile function, so the empirical error distribution is
    exactly the intended one -- no sampling noise, no per-visit randomness.
    """
    u = _unit_field(nodes, seed)
    order = sorted(u, key=lambda n: u[n])
    m = len(order)
    err = {}
    for i, n in enumerate(order):
        q = (i + 0.5) / m
        err[n] = scale * ((1.0 - q) ** (-1.0 / tail_index) - 1.0)

    def h(n):
        base = hstar.get(n, float("inf"))
        if base == float("inf"):
            return base
        return max(0.0, base - min(err.get(n, 0.0), base))

    return h


def inconsistent_spikes(h: Heur, spikes: Dict[Node, float]) -> Heur:
    """Lower h by a fixed amount at named nodes, creating inconsistency.

    The per-edge deficit kappa = max[h(u) - c(u,v) - h(v)]^+ can then be measured
    with `kappa` below; the pair is the workbench for the inconsistency calculus.
    """
    return lambda n: max(0.0, h(n) - spikes.get(n, 0.0))


def kappa(graph, h: Heur) -> float:
    """Largest per-edge consistency violation: max over (u,v) of h(u)-c(u,v)-h(v)."""
    worst = 0.0
    for u in graph.nodes:
        hu = h(u)
        if hu == float("inf"):
            continue
        for v, c in graph.succ(u):
            hv = h(v)
            if hv == float("inf"):
                continue
            worst = max(worst, hu - c - hv)
    return worst


def is_admissible(graph, h: Heur, hstar: Dict[Node, float], tol: float = 1e-9) -> bool:
    """True iff h(n) <= h*(n) for every node with a finite h*."""
    for n in graph.nodes:
        hs = hstar.get(n, float("inf"))
        if hs < float("inf") and h(n) > hs + tol:
            return False
    return True


def is_consistent(graph, h: Heur, tol: float = 1e-9) -> bool:
    """True iff h(u) <= c(u,v) + h(v) for every edge."""
    return kappa(graph, h) <= tol
