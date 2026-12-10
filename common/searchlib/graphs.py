"""Problem generators and exact goal distances.

A problem is the quadruple (start, succ, is_goal, h_star) where `succ(u)` yields
(v, cost) pairs.  Explicit graphs additionally expose `nodes`, so that h* can be
computed once by a reverse Dijkstra sweep and reused as a dict lookup.
"""
from __future__ import annotations

import heapq
from typing import Callable, Dict, Iterable, List, Sequence, Tuple

import numpy as np

Node = object
Edge = Tuple[Node, float]


class Graph:
    """An explicit finite graph with unit-or-weighted directed edges."""

    def __init__(self, adj: Dict[Node, List[Edge]], start: Node, goals: Sequence[Node]):
        self.adj = adj
        self.start = start
        self.goals = list(goals)

    @property
    def nodes(self) -> List[Node]:
        return list(self.adj)

    def succ(self, u: Node) -> Iterable[Edge]:
        return self.adj.get(u, ())

    def is_goal(self, u: Node) -> bool:
        return u in set(self.goals)

    def reverse(self) -> Dict[Node, List[Edge]]:
        rev: Dict[Node, List[Edge]] = {u: [] for u in self.adj}
        for u, es in self.adj.items():
            for v, c in es:
                rev.setdefault(v, []).append((u, c))
        return rev

    def h_star(self) -> Dict[Node, float]:
        return h_star(self, self.goals)


def h_star(graph: Graph, goals: Sequence[Node]) -> Dict[Node, float]:
    """Exact cost-to-go for every node, by Dijkstra on the reversed graph.

    Unreachable nodes are assigned math.inf.
    """
    rev = graph.reverse()
    dist: Dict[Node, float] = {u: float("inf") for u in graph.adj}
    pq: List[Tuple[float, int, Node]] = []
    for i, g in enumerate(goals):
        dist[g] = 0.0
        heapq.heappush(pq, (0.0, i, g))
    tie = len(goals)
    while pq:
        d, _, u = heapq.heappop(pq)
        if d > dist.get(u, float("inf")):
            continue
        for v, c in rev.get(u, ()):
            nd = d + c
            if nd < dist.get(v, float("inf")):
                dist[v] = nd
                heapq.heappush(pq, (nd, tie, v))
                tie += 1
    return dist


# ---------------------------------------------------------------- generators

def uniform_tree(b: int, depth: int) -> Graph:
    """Complete b-ary tree of the given depth, unit edge costs, one goal.

    Nodes are strings: "" is the root and a child appends a digit.  The goal is
    the leftmost leaf "0"*depth, so h*(node) = depth - len(node) along the
    solution path and (depth - len) + 2*(off-path depth) elsewhere.  Used as a
    deterministic workbench; no random heuristic is ever attached here.
    """
    adj: Dict[Node, List[Edge]] = {}
    frontier = [""]
    for _ in range(depth):
        nxt = []
        for u in frontier:
            kids = [u + str(i) for i in range(b)]
            adj[u] = [(k, 1.0) for k in kids]
            nxt.extend(kids)
        frontier = nxt
    for u in frontier:
        adj[u] = []
    return Graph(adj, start="", goals=["0" * depth])


def grid(width: int, height: int, p_obstacle: float = 0.0, rng=None,
         diag: bool = False) -> Graph:
    """4- or 8-connected grid with unit costs and random obstacles.

    Start is (0,0) and the goal is (width-1, height-1); both are kept free.
    """
    rng = np.random.default_rng(0) if rng is None else rng
    blocked = set()
    if p_obstacle > 0:
        mask = rng.random((width, height)) < p_obstacle
        mask[0, 0] = False
        mask[width - 1, height - 1] = False
        blocked = {(int(x), int(y)) for x, y in zip(*np.nonzero(mask))}
    steps = [(1, 0), (-1, 0), (0, 1), (0, -1)]
    if diag:
        steps += [(1, 1), (1, -1), (-1, 1), (-1, -1)]
    adj: Dict[Node, List[Edge]] = {}
    for x in range(width):
        for y in range(height):
            if (x, y) in blocked:
                continue
            es = []
            for dx, dy in steps:
                nx, ny = x + dx, y + dy
                if 0 <= nx < width and 0 <= ny < height and (nx, ny) not in blocked:
                    es.append(((nx, ny), 1.0))
            adj[(x, y)] = es
    return Graph(adj, start=(0, 0), goals=[(width - 1, height - 1)])


def lattice(dims: Sequence[int]) -> Graph:
    """Monotone k-dimensional lattice {0..n_i} with unit steps (+1 per axis).

    The canonical family for "commuting subgoals": every monotone path from the
    origin to the far corner is optimal, so the number of optimal paths is a
    multinomial coefficient.  Start = all zeros, goal = the far corner.
    """
    dims = list(dims)
    k = len(dims)
    ranges = [range(d + 1) for d in dims]
    adj: Dict[Node, List[Edge]] = {}

    def rec(prefix: Tuple[int, ...], i: int):
        if i == k:
            es = []
            for j in range(k):
                if prefix[j] < dims[j]:
                    nxt = list(prefix)
                    nxt[j] += 1
                    es.append((tuple(nxt), 1.0))
            adj[prefix] = es
            return
        for v in ranges[i]:
            rec(prefix + (v,), i + 1)

    rec((), 0)
    return Graph(adj, start=tuple([0] * k), goals=[tuple(dims)])


def random_digraph(n: int, m: int, rng, cost_lo: float = 1.0,
                   cost_hi: float = 1.0) -> Graph:
    """Random directed graph on nodes 0..n-1 with m edges and a reachable goal.

    A random Hamiltonian-ish backbone 0 -> 1 -> ... -> n-1 guarantees that the
    goal is reachable; the remaining edges are drawn uniformly without self
    loops.  Costs are uniform in [cost_lo, cost_hi] (constant when equal).
    """
    adj: Dict[Node, List[Edge]] = {u: [] for u in range(n)}

    def cost() -> float:
        if cost_hi == cost_lo:
            return float(cost_lo)
        return float(rng.uniform(cost_lo, cost_hi))

    for u in range(n - 1):
        adj[u].append((u + 1, cost()))
    extra = max(0, m - (n - 1))
    if extra:
        us = rng.integers(0, n, size=extra)
        vs = rng.integers(0, n, size=extra)
        for u, v in zip(us, vs):
            if u != v:
                adj[int(u)].append((int(v), cost()))
    return Graph(adj, start=0, goals=[n - 1])


def implicit(graph: Graph, h: Callable[[Node], float]):
    """Bundle a Graph and a heuristic into the (start, succ, is_goal, h) tuple
    that `bestfirst.best_first` consumes."""
    goals = set(graph.goals)
    return graph.start, graph.succ, (lambda u: u in goals), h
