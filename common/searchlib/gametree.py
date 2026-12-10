"""Uniform random game trees and the classical search algorithms on them.

A tree is held as its leaf vector: a uniform b-ary tree of depth d is the array of
its b^d leaf values, and the node at depth k with index j covers the leaf block
[j*b^(d-k), (j+1)*b^(d-k)).  Depth 0 is the root and is a MAX node, so depth k is
MAX when k is even.  Full minimax is vectorised; alpha-beta, SSS* and SCOUT are
recursive and count the leaves they evaluate.
"""
from __future__ import annotations

import heapq
from dataclasses import dataclass
from typing import Callable, List, Optional, Sequence, Tuple

import numpy as np

INF = float("inf")


@dataclass
class GameTree:
    b: int
    d: int
    leaves: np.ndarray

    def __post_init__(self):
        if self.leaves.size != self.b ** self.d:
            raise ValueError(f"expected {self.b ** self.d} leaves, got {self.leaves.size}")

    def is_max(self, depth: int) -> bool:
        return depth % 2 == 0


# ------------------------------------------------------------------ generators

def iid_leaves(b: int, d: int, rng, dist: str = "uniform") -> GameTree:
    """Pearl's model: independent identically distributed leaf values."""
    n = b ** d
    if dist == "uniform":
        v = rng.random(n)
    elif dist == "normal":
        v = rng.standard_normal(n)
    else:
        raise ValueError("dist must be 'uniform' or 'normal'")
    return GameTree(b, d, v)


def incremental_leaves(b: int, d: int, rng, dist: str = "normal") -> GameTree:
    """N-game / incremental model: a leaf's value is the sum of the increments
    along its root-to-leaf path, so siblings are positively correlated."""
    v = np.zeros(1)
    for _ in range(d):
        if dist == "normal":
            inc = rng.standard_normal((v.size, b))
        elif dist == "pm1":
            inc = rng.choice([-1.0, 1.0], size=(v.size, b))
        else:
            raise ValueError("dist must be 'normal' or 'pm1'")
        v = (v[:, None] + inc).ravel()
    return GameTree(b, d, v)


def win_loss_leaves(b: int, d: int, p: float, rng) -> GameTree:
    """Boolean leaves: a win (1.0) with probability p, else a loss (0.0).

    The bias at which the root outcome is undecided depends on the parity of d: use
    critical_win_probability(b, d), not a single constant."""
    return GameTree(b, d, (rng.random(b ** d) < p).astype(float))


def random_termination_leaves(b: int, d: int, q: float, rng) -> GameTree:
    """Each internal node is terminal with probability q; terminal nodes take a
    U[0,1] payoff and their whole subtree is collapsed to that constant."""
    v = rng.random(b ** d)
    for k in range(d - 1, 0, -1):
        span = b ** (d - k)
        nodes = b ** k
        stop = rng.random(nodes) < q
        payoff = rng.random(nodes)
        blocks = v.reshape(nodes, span)
        blocks[stop, :] = payoff[stop, None]
        v = blocks.ravel()
    return GameTree(b, d, v)


def noisy_eval(tree: GameTree, sigma: float, rng) -> GameTree:
    """Add independent Gaussian evaluation error of scale sigma to every leaf."""
    return GameTree(tree.b, tree.d, tree.leaves + sigma * rng.standard_normal(tree.leaves.size))


# -------------------------------------------------------------------- minimax

def level_values(tree: GameTree) -> List[np.ndarray]:
    """Values of every node, level by level: entry k is the array over depth-k
    nodes.  Vectorised, so full minimax costs one pass over the leaves."""
    levels: List[Optional[np.ndarray]] = [None] * (tree.d + 1)
    levels[tree.d] = tree.leaves
    v = tree.leaves
    for k in range(tree.d - 1, -1, -1):
        m = v.reshape(-1, tree.b)
        v = m.max(axis=1) if k % 2 == 0 else m.min(axis=1)
        levels[k] = v
    return levels  # type: ignore[return-value]


def minimax(tree: GameTree) -> Tuple[float, int]:
    """Exact root value and the number of leaves evaluated (all of them)."""
    return float(level_values(tree)[0][0]), tree.leaves.size


def root_move(tree: GameTree) -> int:
    """Index of the root's optimal child (the move minimax would play)."""
    return int(np.argmax(level_values(tree)[1]))


# ------------------------------------------------------------------ alpha-beta

OrderFn = Callable[[int, int], Sequence[int]]


def _ordering(tree: GameTree, order) -> Optional[OrderFn]:
    """Resolve the `order` argument into a callable (depth, node index) -> order."""
    if order is None:
        return None
    if callable(order):
        return order
    if order in ("perfect", "worst"):
        levels = level_values(tree)
        best_first = order == "perfect"

        def fn(k: int, j: int) -> Sequence[int]:
            kids = levels[k + 1][j * tree.b:(j + 1) * tree.b]
            asc = np.argsort(kids, kind="stable")
            # A MAX node wants its best (largest) child first; a MIN node its
            # smallest.  "worst" reverses whatever "perfect" would do.
            want_desc = (k % 2 == 0) == best_first
            return list(asc[::-1]) if want_desc else list(asc)

        return fn
    raise ValueError("order must be None, 'perfect', 'worst' or a callable")


def alphabeta(tree: GameTree, order=None) -> Tuple[float, int]:
    """Alpha-beta with cutoffs, returning (root value, leaves evaluated).

    With `order='perfect'` it evaluates exactly b^ceil(d/2) + b^floor(d/2) - 1
    leaves, Knuth and Moore's minimal tree.
    """
    b, d, leaves = tree.b, tree.d, tree.leaves
    fn = _ordering(tree, order)
    count = 0

    def rec(k: int, j: int, alpha: float, beta: float) -> float:
        nonlocal count
        if k == d:
            count += 1
            return float(leaves[j])
        kids = range(b) if fn is None else fn(k, j)
        if k % 2 == 0:  # MAX
            val = -INF
            for i in kids:
                val = max(val, rec(k + 1, j * b + int(i), alpha, beta))
                alpha = max(alpha, val)
                if alpha >= beta:
                    break
            return val
        val = INF
        for i in kids:
            val = min(val, rec(k + 1, j * b + int(i), alpha, beta))
            beta = min(beta, val)
            if beta <= alpha:
                break
        return val

    return rec(0, 0, -INF, INF), count


# ------------------------------------------------------------------------ SCOUT

def scout(tree: GameTree) -> Tuple[float, int]:
    """Pearl's SCOUT: evaluate the first child, then only test the others.

    TEST answers a boolean comparison without computing the value; a child is
    evaluated in full only when the test says it can change the running value.
    """
    b, d, leaves = tree.b, tree.d, tree.leaves
    count = 0

    def test(k: int, j: int, v: float, greater: bool) -> bool:
        """True iff value(node) > v (greater) or value(node) < v (not greater)."""
        nonlocal count
        if k == d:
            count += 1
            return float(leaves[j]) > v if greater else float(leaves[j]) < v
        is_max = k % 2 == 0
        # A MAX node beats v iff some child does; a MIN node iff every child does.
        agg_any = is_max if greater else not is_max
        for i in range(b):
            r = test(k + 1, j * b + i, v, greater)
            if agg_any and r:
                return True
            if not agg_any and not r:
                return False
        return not agg_any

    def evaluate(k: int, j: int) -> float:
        nonlocal count
        if k == d:
            count += 1
            return float(leaves[j])
        is_max = k % 2 == 0
        v = evaluate(k + 1, j * b)
        for i in range(1, b):
            if test(k + 1, j * b + i, v, greater=is_max):
                v = evaluate(k + 1, j * b + i)
        return v

    return evaluate(0, 0), count


# -------------------------------------------------------------------- SSS-star

_LIVE, _SOLVED = 0, 1


def sss_star(tree: GameTree) -> Tuple[float, int]:
    """Stockman's SSS*, the best-first counterpart of alpha-beta.

    OPEN holds (node, status, merit) triples, popped by descending merit.  SSS*
    never evaluates a leaf that alpha-beta would skip (Stockman dominance), which
    the tests check directly.
    """
    b, d, leaves = tree.b, tree.d, tree.leaves
    count = 0
    order = 0
    # heap entries: (-merit, insertion order, depth, index, status)
    open_heap: List[Tuple[float, int, int, int, int]] = [(-INF, 0, 0, 0, _LIVE)]

    def push(merit: float, k: int, j: int, s: int):
        nonlocal order
        order += 1
        heapq.heappush(open_heap, (-merit, order, k, j, s))

    while open_heap:
        neg, _, k, j, s = heapq.heappop(open_heap)
        h = -neg
        if s == _LIVE:
            if k == d:
                count += 1
                push(min(h, float(leaves[j])), k, j, _SOLVED)
            elif k % 2 == 0:  # MAX node: every child is a candidate
                for i in range(b):
                    push(h, k + 1, j * b + i, _LIVE)
            else:  # MIN node: children left to right
                push(h, k + 1, j * b, _LIVE)
        else:
            if k == 0:
                return h, count
            pk, pj = k - 1, j // b
            if pk % 2 == 0:  # parent is MAX: this child realises the maximum
                open_heap = [e for e in open_heap
                             if not (e[2] >= pk and (e[3] // (b ** (e[2] - pk))) == pj)]
                heapq.heapify(open_heap)
                push(h, pk, pj, _SOLVED)
            else:  # parent is MIN: move to the next sibling, else solve the parent
                if j % b < b - 1:
                    push(h, k, j + 1, _LIVE)
                else:
                    push(h, pk, pj, _SOLVED)
    raise RuntimeError("SSS* exhausted OPEN without solving the root")


# ----------------------------------------------------------------- backup rules

def backup(tree: GameTree, rule: str = "minimax") -> float:
    """Propagate leaf values to the root under a named backup rule.

    minimax  max/min alternating (Pearl's default)
    product  Nau's product propagation on win probabilities: a MAX node is lost
             only if every child is lost, a MIN node won only if every child is won
    average  the averaging rule, for the pathology comparisons
    """
    v = tree.leaves
    for k in range(tree.d - 1, -1, -1):
        m = v.reshape(-1, tree.b)
        if rule == "minimax":
            v = m.max(axis=1) if k % 2 == 0 else m.min(axis=1)
        elif rule == "product":
            v = 1.0 - np.prod(1.0 - m, axis=1) if k % 2 == 0 else np.prod(m, axis=1)
        elif rule == "average":
            v = m.mean(axis=1)
        else:
            raise ValueError("rule must be 'minimax', 'product' or 'average'")
    return float(v[0])


def _xi(b: int) -> float:
    """The positive root of x^b + x - 1 = 0, by bisection."""
    lo, hi = 0.0, 1.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mid ** b + mid - 1.0 > 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def branching_factor(b: int) -> float:
    """Pearl's alpha-beta branching factor R_b = xi_b / (1 - xi_b), where xi_b is
    the positive root of x^b + x - 1 = 0.  R_2 = 1.618..., R_3 = 2.148..."""
    xi = _xi(b)
    return xi / (1.0 - xi)


def critical_win_probability(b: int, depth: int) -> float:
    """Probability that a node at `depth` is a win for the root player in the critical
    game, where the root's outcome stays undecided however deep the tree.

    MAX nodes (even depth) win with probability xi_b and MIN nodes (odd depth) with
    xi_b^b = 1 - xi_b, since a MIN node wins only if all b MAX children do.  Pass the
    leaf depth d to get the bias for win_loss_leaves."""
    xi = _xi(b)
    return xi if depth % 2 == 0 else 1.0 - xi
