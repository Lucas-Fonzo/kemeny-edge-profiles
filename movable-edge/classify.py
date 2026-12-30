"""Check the mechanism of each of the 1,223 separating pairs in pairs.csv, with K and D1 in exact fractions.
Run from this folder: python classify.py [--full]. With --full it also recomputes every D2 (much longer).

single twist: one graph becomes the other by exchanging two vertices u, v in part of the graph.
reglued blocks: both graphs have the same blocks up to isomorphism, joined at different cut vertices.
movable edge: neither of these; gadget.py treats these pairs."""
import csv, sys
from collections import Counter
from itertools import combinations
from multiprocessing import Pool
from pathlib import Path
import networkx as nx
from gadget import profile


def twists(g):
    for u, v in combinations(g, 2):
        parts = [set(c) for c in nx.connected_components(g.subgraph(set(g) - {u, v}))]; t = {u: v, v: u}
        for k in range(1, 1 << (len(parts) - 1)):
            X = set().union(*(c for i, c in enumerate(parts) if k >> i & 1))
            yield nx.Graph((t.get(a, a), t.get(b, b)) if a in X or b in X else (a, b) for a, b in g.edges)


def same_blocks(a, b):
    A, B = ([nx.Graph(g.subgraph(c)) for c in nx.biconnected_components(g)] for g in (a, b))
    for x in A:
        i = next((i for i, y in enumerate(B) if nx.is_isomorphic(x, y)), None)
        if i is None: return False
        B.pop(i)
    return not B


def check(row):
    a, b = (nx.from_graph6_bytes(row[c].encode()) for c in ("graph6_A", "graph6_B"))
    assert len(a) == len(b) == 12 and nx.is_connected(a) and nx.is_connected(b) and not nx.is_isomorphic(a, b)
    assert a.size() == b.size() == int(row["edges"]) and all(profile(a, r) == profile(b, r) for r in (0, 1)) and str(*profile(a, 0)) == row["K"]
    if "--full" in sys.argv: p, q = profile(a, 2), profile(b, 2); assert (p - q).total() == int(row["unmatched_D2"]) > 0
    if any(nx.faster_could_be_isomorphic(x, b) and nx.is_isomorphic(x, b) for x in twists(a)): kind = "single twist"
    else: kind = "reglued blocks" if same_blocks(a, b) else "movable edge"
    assert kind == row["mechanism"], row
    return kind


if __name__ == "__main__":
    rows = list(csv.DictReader(open(Path(__file__).resolve().parent/"pairs.csv"))); assert len({(r["graph6_A"], r["graph6_B"]) for r in rows}) == 1223
    with Pool(4) as p: c = Counter(p.imap_unordered(check, rows, 8))
    assert c == {"single twist": 1183, "reglued blocks": 27, "movable edge": 13}; print("PASS", dict(c), "with D2" if "--full" in sys.argv else "")
