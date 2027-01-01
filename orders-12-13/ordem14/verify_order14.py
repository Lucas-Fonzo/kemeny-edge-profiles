"""Check Henryk Sobon's separating pairs of orders 14 and 15 with the exact characteristic-polynomial routine in stress.py.
Sources of the graphs, both in https://github.com/Lucas-Fonzo/kemeny-edge-profiles/issues/1
  first pair of order 14 and its extension to order 15: #issuecomment-8187452270
  robust pair of order 14: #issuecomment-8256393832"""
import sys
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import networkx as nx
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from stress import K
assert __debug__, "Run without -O"
FIRST = (r"Mkov~gwY[rKddLBf_", r"M|oB{zde@ihjLlRm?")
ROBUST = (r"MkYRKv~{MWf`KtBy_", r"MkYRKv~rN_f`BtKy_")
# order, graphs, witness in D2, unmatched D2 entries per graph, double deletions that raise the diameter
PAIRS = [(14, FIRST, Q(21068664137, 1627862458), 560, 8),
         (15, FIRST, Q(454199469140037, 33115337855209), 720, 0),
         (14, ROBUST, Q(1272976709, 98389028), 400, 0)]


def short(g):
    """Every two vertices are adjacent or have a common neighbour."""
    return all(v in g[u] or set(g[u]) & set(g[v]) for u, v in combinations(g, 2))


def value(n, edges):
    g = nx.empty_graph(n)
    g.add_edges_from(edges)
    return K(n, edges) if nx.is_connected(g) else None


for n, codes, w, unmatched, up in PAIRS:
    P, G = [], []
    for code in codes:
        g = nx.from_graph6_bytes(code.encode())
        g.add_edges_from((v, u) for v in range(14, n) for u in range(14))
        assert short(g) and nx.density(g) < 1
        E = sorted(tuple(sorted(e)) for e in g.edges)
        D = [Counter(value(n, [e for e in E if e not in c]) for c in combinations(E, r)) for r in range(3)]
        longer = 0
        for c in combinations(E, 2):
            h = g.copy()
            h.remove_edges_from(c)
            longer += not short(h)
        G.append(g)
        P.append((D, longer))
    (a, x), (b, y) = P
    assert not nx.is_isomorphic(*G) and a[0] == b[0] and a[1] == b[1] and a[2] != b[2]
    assert (a[2] - b[2]).total() == (b[2] - a[2]).total() == unmatched and x == y == up and (a[2][w], b[2][w]) == (2, 0)
    print(f"PASS order {n}: K = {next(iter(a[0]))}, equal D1, {unmatched} of {a[2].total()} D2 entries unmatched, {up} double deletions raise the diameter")
