"""Best-first search family with the instrumentation the program's theorems need.

`best_first` covers A* (w=1), weighted A* (w>1) and greedy best-first (greedy=True)
in one routine, counting expansions, generations, reopenings and peak OPEN size.
`idastar` is the memory-free counterpart.  Every routine is deterministic: ties are
broken by an explicit rule, never by dict or heap order.
"""
from __future__ import annotations

import heapq
from dataclasses import dataclass, field
from typing import Callable, Dict, Iterable, List, Optional, Tuple

Node = object


@dataclass
class Result:
    cost: float = float("inf")
    expansions: int = 0
    generations: int = 0
    reopenings: int = 0
    max_open: int = 0
    iterations: int = 0
    censored: bool = False
    path: List[Node] = field(default_factory=list)

    @property
    def solved(self) -> bool:
        return self.cost < float("inf")


def _tie_key(tie: str, g: float, h: float) -> float:
    """Secondary key, smaller is popped first."""
    if tie == "max_g":
        return -g
    if tie == "min_g":
        return g
    if tie == "min_h":
        return h
    raise ValueError("tie must be 'max_g', 'min_g' or 'min_h'")


def best_first(start: Node, succ: Callable[[Node], Iterable[Tuple[Node, float]]],
               is_goal: Callable[[Node], bool], h: Callable[[Node], float],
               *, w: float = 1.0, greedy: bool = False, reopen: bool = True,
               tie: str = "max_g", cap: int = 10 ** 7) -> Result:
    """A* / weighted A* / greedy best-first with full instrumentation.

    f = g + w*h, or f = h when greedy.  With `reopen=False` a node is expanded at
    most once (the bounded-suboptimal variant).  `cap` bounds expansions; hitting
    it sets `censored` and leaves `cost` infinite -- censoring is always reported,
    never silently dropped.
    """
    res = Result()
    g: Dict[Node, float] = {start: 0.0}
    parent: Dict[Node, Optional[Node]] = {start: None}
    expanded: set = set()
    h0 = h(start)
    order = 0
    # Each entry carries the g it was pushed with, so that an entry superseded by a
    # cheaper path can be recognised as stale and skipped rather than re-expanded.
    open_heap: List[Tuple[float, float, int, float, Node]] = [
        (h0 if greedy else w * h0, _tie_key(tie, 0.0, h0), order, 0.0, start)]
    res.generations = 1

    while open_heap:
        res.max_open = max(res.max_open, len(open_heap))
        f, _, _, gu, u = heapq.heappop(open_heap)
        if gu > g[u] + 1e-12:
            continue
        # A non-stale entry for a node already expanded can only come from a strict
        # improvement found after that expansion: a genuine reopening.
        if u in expanded:
            res.reopenings += 1
        expanded.add(u)
        res.expansions += 1
        if res.expansions > cap:
            res.censored = True
            return res
        if is_goal(u):
            res.cost = g[u]
            node, path = u, []
            while node is not None:
                path.append(node)
                node = parent[node]
            res.path = list(reversed(path))
            return res
        for v, c in succ(u):
            ng = gu + c
            if ng < g.get(v, float("inf")) - 1e-12:
                if v in expanded and not reopen:
                    # Leave a closed node untouched: lowering its g without
                    # re-expanding it would make the returned cost disagree with
                    # the cost of the returned path.
                    continue
                g[v] = ng
                parent[v] = u
                hv = h(v)
                if hv != hv:
                    raise ValueError(f"heuristic returned NaN at {v!r}")
                if hv == float("inf"):
                    continue
                order += 1
                res.generations += 1
                key = hv if greedy else ng + w * hv
                heapq.heappush(open_heap, (key, _tie_key(tie, ng, hv), order, ng, v))
    return res


def dijkstra_cost(start: Node, succ, is_goal) -> float:
    """Reference optimal cost, used by the tests to pin A* down."""
    return best_first(start, succ, is_goal, lambda n: 0.0).cost


def idastar(start: Node, succ, is_goal, h, *, cap: int = 10 ** 7) -> Result:
    """Iterative-deepening A*: the memory-free counterpart of A*.

    Counts total expansions across all iterations and the number of iterations
    (distinct f-thresholds), which is what the re-expansion overhead theorems need.
    """
    res = Result()
    bound = h(start)
    while True:
        res.iterations += 1
        stack: List[Tuple[Node, float, Iterable]] = [(start, 0.0, iter(succ(start)))]
        path = [start]
        res.expansions += 1
        nxt = float("inf")
        found = False
        while stack:
            if res.expansions > cap:
                res.censored = True
                return res
            u, gu, it = stack[-1]
            if is_goal(u):
                res.cost = gu
                res.path = list(path)
                found = True
                break
            child = next(it, None)
            if child is None:
                stack.pop()
                path.pop()
                continue
            v, c = child
            gv = gu + c
            fv = gv + h(v)
            if fv > bound + 1e-12:
                nxt = min(nxt, fv)
                continue
            res.generations += 1
            res.expansions += 1
            stack.append((v, gv, iter(succ(v))))
            path.append(v)
        if found or nxt == float("inf"):
            return res
        bound = nxt


EPS = 1e-9


def surely_expanded(graph, h: Callable[[Node], float], c_star: float,
                    w: float = 1.0) -> set:
    """Dechter--Pearl's must-expand set: the nodes n for which some path P from the
    start to n keeps g_P(n') + h(n') below C*/w at every n' on P.

    Call a path *valid* when it satisfies that condition. Validity is prefix-closed,
    and a valid path extends across an edge exactly when the extension itself stays
    below the threshold -- a test that is monotone in g. So the minimum g over valid
    paths is computed by an ordinary Dijkstra sweep restricted to valid nodes: if the
    cheapest valid path to u cannot cross an edge, no dearer one can either. Pruning
    on the bottleneck alone would be wrong, because two paths to the same node can
    trade a lower bottleneck against a lower g.

    Every w-admissible algorithm expands this set, so it is the lower bound against
    which the projects in this program measure real algorithms.
    """
    import heapq as _hq
    thresh = c_star / w
    s = graph.start
    if h(s) >= thresh - EPS:
        return set()
    dist: Dict[Node, float] = {s: 0.0}
    pq: List[Tuple[float, int, Node]] = [(0.0, 0, s)]
    settled = set()
    order = 0
    while pq:
        g, _, u = _hq.heappop(pq)
        if u in settled:
            continue
        settled.add(u)
        for v, c in graph.succ(u):
            hv = h(v)
            ng = g + c
            if hv == float("inf") or ng + hv >= thresh - EPS:
                continue
            if ng < dist.get(v, float("inf")) - EPS:
                dist[v] = ng
                order += 1
                _hq.heappush(pq, (ng, order, v))
    return settled
