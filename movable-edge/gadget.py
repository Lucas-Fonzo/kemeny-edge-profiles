"""The movable-edge gadget: exact checks behind README.md. One to two minutes. Run from this folder: python gadget.py

1. Symbolic: moving the edge preserves the interior determinant, the Schur complement on the terminals up to order t,
   and the sum of its entries at order t^2. This is the computational part of Proposition 1.
2. Order 12: every graph made of two gadgets on the same four terminals. K always ties. The symmetry condition of
   Proposition 2 selects exactly the 13 pairs of pairs.csv, and D1 ties for those pairs only.
3. The 13 pairs: D2 differs in 121 entries, and the chromatic polynomials differ, so the cycle matroids are not isomorphic.
4. An example where the symmetry only exchanges sides by swapping the two gadgets, and D1 differs."""
import csv, sys
from collections import Counter
from itertools import combinations, permutations
from pathlib import Path
import networkx as nx, numpy as np, sympy as sp
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parent))
from stress import K
if not __debug__: raise SystemExit("Run without -O: the assertions are the checks.")


def gadget(name, terminals, side):
    """side 0 has the movable edge at x, side 1 at y."""
    x, y, z, p = (name + v for v in "xyzp"); a, b, c, d = terminals
    return [(p, x), (p, y), (x, y), (a, x), (a, z), (b, x), (b, z), (c, y), (c, z), (d, y), (d, z), ((x, y)[side], z)]


def reduced(side):
    """Interior determinant and Schur complement on a, b, c, d of (1+t)D - A for the gadget alone."""
    t = sp.Symbol("t"); V = "abcdxyzp"; A = sp.zeros(8)
    for u, v in gadget("", "abcd", side): i, j = V.index(u), V.index(v); A[i, j] = A[j, i] = 1
    M = (1 + t)*sp.diag(*[sum(A[i, :]) for i in range(8)]) - A; I = M[4:, 4:]; det = sp.expand(I.det())
    return t, det, (M[:4, :4] - M[:4, 4:]*(I.adjugate()/det)*M[4:, :4]).applyfunc(sp.cancel)


def value(n, edges):
    g = nx.empty_graph(n); g.add_edges_from(edges)
    return K(n, edges) if nx.is_connected(g) else None


def profile(g, r):
    g = nx.convert_node_labels_to_integers(g); E = [tuple(e) for e in g.edges]
    return Counter(value(len(g), [e for e in E if e not in cut]) for cut in combinations(E, r))


def same_pair(p, q):
    return any(nx.is_isomorphic(p[0], q[i]) and nx.is_isomorphic(p[1], q[1 - i]) for i in (0, 1))


def symmetric(T2, H):
    """Is there a symmetry of H that exchanges {a,b} with {c,d} and, in gadget 2, T2[:2] with T2[2:]?"""
    H = {frozenset(e) for e in H}
    for image in permutations("abcd"):
        f = dict(zip("abcd", image)); im = lambda s: {f[v] for v in s}
        if im("ab") == set("cd") and im(T2[:2]) == set(T2[2:]) and {frozenset(im(e)) for e in H} == H: return True
    return False


def chromatic(g):
    """Values of the chromatic polynomial at 3, ..., 11, by inclusion-exclusion over independent sets."""
    g = nx.convert_node_labels_to_integers(g); n = len(g); N = [sum(1 << v for v in g[u]) for u in g]; I = [1]*(1 << n)
    for s in range(1, 1 << n): v = s.bit_length() - 1; r = s ^ (1 << v); I[s] = I[r] + I[r & ~N[v]]
    return [sum((-1)**(n - s.bit_count())*I[s]**q for s in range(1 << n)) for q in range(3, 12)]


def main():
    (t, d0, S0), (_, d1, S1) = reduced(0), reduced(1); dif = (S0 - S1).applyfunc(sp.cancel)
    term = lambda k: dif.applyfunc(lambda e: sp.simplify(sp.diff(e, t, k).subs(t, 0)/sp.factorial(k)))
    assert sp.expand(d0 - d1) == 0 and term(0) == term(1) == sp.zeros(4) and term(2) != sp.zeros(4) and sum(term(2)) == 0
    print("1. PASS  interior determinant", sp.factor(d0), "| order t^2 difference", term(2).tolist())

    found = [[nx.from_graph6_bytes(r[c].encode()) for c in ("graph6_A", "graph6_B")] for r in csv.DictReader(open(HERE/"pairs.csv")) if r["mechanism"] == "movable edge"]
    assert len(found) == 13; sides = {True: [], False: []}; pairs = list(combinations("abcd", 2))
    for T2 in ("abcd", "acbd"):
        for bits in range(64):
            H = [e for i, e in enumerate(pairs) if bits >> i & 1]
            for m in (0, 1):
                P = [nx.Graph(gadget("1", "abcd", m) + gadget("2", T2, k) + H) for k in (0, 1)]; L = sides[symmetric(T2, H)]
                if not nx.is_isomorphic(*P) and not any(same_pair(P, q) for q in L): L.append(P)
    assert not any(same_pair(p, q) for p in sides[True] for q in sides[False])
    for ok, L in sides.items():
        for P in L: assert profile(P[0], 0) == profile(P[1], 0) and (profile(P[0], 1) == profile(P[1], 1)) == ok
    assert len(sides[True]) == 13 and all(any(same_pair(p, q) for q in found) for p in sides[True]) and len(sides[False]) == 38
    print("2. PASS  51 pairs with equal K; the 13 with the symmetry are the 13 found by the search, and D1 differs in the other 38")

    for A, B in found:
        a, b = profile(A, 2), profile(B, 2); assert (a - b).total() == (b - a).total() == 121 and chromatic(A) != chromatic(B)
    print("3. PASS  D2 differs in 121 entries and the chromatic polynomials differ in all 13 pairs")

    A, B = (nx.from_graph6_bytes(c.encode()) for c in ("KyTXPW?CgJay", "KyTXPW?CgJax")); a, b = profile(A, 1), profile(B, 1)
    H = next((H for r in range(7) for H in combinations(pairs, r) if same_pair((A, B), [nx.Graph(gadget("1", "abcd", 0) + gadget("2", "acbd", k) + list(H)) for k in (0, 1)])), None)
    assert H and not symmetric("acbd", H) and profile(A, 0) == profile(B, 0) and (a - b).total() == 11
    print("4. PASS  terminal edges", *map("".join, H), ": K =", *profile(A, 0), "for both graphs, and D1 differs in 11 of 26 entries")


if __name__ == "__main__": main()
