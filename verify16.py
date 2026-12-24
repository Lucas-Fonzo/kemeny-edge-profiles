"""Reproduce Soboń's two diameter-two examples by exact characteristic polynomials."""

from collections import Counter, defaultdict
from itertools import combinations as pairs
from fractions import Fraction as Q
from stress import K
from pathlib import Path
import csv

if not __debug__:
    raise RuntimeError("Run without -O")
outdir = Path(__file__).resolve().parent / "diameter-two"
outdir.mkdir(exist_ok=True)


def robust(adj):
    """Noncomplete simple graphs with at least two edges, adjacency sets indexed from zero."""
    return all(
        len(adj[u] & adj[v]) + int(v in adj[u]) >= 3
        for u, v in pairs(range(len(adj)), 2)
    )


allpairs = list(pairs(range(16), 2))
R = {e for e in allpairs if e[0] // 4 == e[1] // 4 or e[0] % 4 == e[1] % 4}
S = {
    (a, b)
    for a, b in allpairs
    if ((a // 4 - b // 4) % 4, (a - b) % 4)
    in {(1, 0), (3, 0), (0, 1), (0, 3), (1, 1), (3, 3)}
}


def run(name, E):
    E = sorted(E)
    m = len(E)
    comp = m == 72
    k, l, mu = (9, 4, 6) if comp else (6, 2, 2)
    adj = [set() for _ in range(16)]
    for i, j in E:
        adj[i].add(j)
        adj[j].add(i)
    assert all(len(x) == k for x in adj)
    assert all(len(adj[x] & adj[y]) == (l if y in adj[x] else mu) for x, y in allpairs)

    def diam(rem):
        ns = [set() for _ in range(16)]
        for x, y in rem:
            ns[x].add(y)
            ns[y].add(x)
        if all(y in ns[x] or ns[x] & ns[y] for x, y in allpairs):
            return 2
        import networkx as nx

        return nx.diameter(nx.Graph(rem))

    def pattern(e, f):
        if set(e) & set(f):
            x, y = set(e) ^ set(f)
            return "triangle" if x in adj[y] else "wedge"
        edges = [(x, y) for x in e for y in f if y in adj[x]]
        if len(edges) != 2:
            return str(len(edges))
        return "opposite" if len(set(sum(edges, ()))) == 4 else "shared"

    results = defaultdict(Counter)
    byedge = defaultdict(Counter)
    cl = Counter()
    ds = Counter()
    with open(outdir / (name + ".csv"), "w", newline="") as file:
        out = csv.writer(file)
        out.writerow(["first", "second", "pattern", "K", "diameter"])
        for r in range(3):
            for cut in pairs(E, r):
                rem = [e for e in E if e not in cut]
                v = K(16, rem)
                assert v
                d = diam(rem)
                ds[r, d] += 1
                assert (not comp and r == 2) or d == 2
                label = ["initial", "single"][r] if r < 2 else pattern(*cut)
                results[label][v] += 1
                if r == 2:
                    for e in cut:
                        byedge[e][v] += 1
                        cl[e] += int(label == "4")
                out.writerow([*cut, *[""] * (2 - r), label, str(v), d])
    assert all(len(c) == 1 for c in results.values())
    assert results.pop("initial") == {Q("117/8" if comp else "63/4"): 1}
    assert results.pop("single") == {Q("8321/568" if comp else "2975/188"): m}
    assert sum(cl.values()) // 6 == dict(R=8, S=0, Rc=24, Sc=16)[name]
    assert ds[2, 2] == dict(R=912, S=864, Rc=2556, Sc=2556)[name]
    assert ds[2, 3] == dict(R=216, S=264, Rc=0, Sc=0)[name]
    assert robust(adj) == (ds[2, 2] == m * (m - 1) // 2)
    print(name, ds, Counter(cl.values()), results, flush=True)
    return results, [(cl[e], byedge[e]) for e in E]


def check(comp):
    a, x = run("Rc", set(allpairs) - R) if comp else run("R", R)
    b, y = run("Sc", set(allpairs) - S) if comp else run("S", S)
    for (c, u), (d, v) in pairs(x + y, 2):
        assert (c == d) == (u == v)
    p = ["0", "1", "shared", "opposite", "3", "4"]
    v = [next(iter(a[i] + b[i])) for i in p]
    assert all(len(a[i] + b[i]) == 1 for i in p + ["triangle", "wedge"])
    assert [a[i].total() - b[i].total() for i in p] == [
        24 * z for z in [1, -4, 4, 2, -4, 1]
    ]
    assert v[-1] - v[0] == Q(-8, (16 * (6 if comp else 2)) * (140 if comp else 92))
    gap = sum(z * (a[i].total() - b[i].total()) for i, z in zip(p, v))
    if comp:
        assert gap == Q(417191, 7388881500)
        assert v[-1] == Q("24653/1680")
        assert (a["4"].total(), b["4"].total()) == (72, 48)
        assert Counter(c for c, _ in x) == {2: 72}
        assert Counter(c for c, _ in y) == {1: 48, 2: 24}
    else:
        assert gap == Q(4283, 407330)
        for i, z, h, j in zip(
            ["wedge", "triangle"] + p,
            "85441/5382 336629/21114 11703/736 122929/7728 257397/16192 87949/5520 1413563/88872 11701/736".split(),
            [144, 96, 216, 288, 288, 72, 0, 24],
            [144, 96, 192, 384, 192, 24, 96, 0],
        ):
            assert a[i] == Counter({Q(z): h}) and b[i] == Counter({Q(z): j})
    print("PASS, F2 gap", gap, flush=True)


if __name__ == "__main__":
    check(False)
    check(True)
