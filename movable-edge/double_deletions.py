"""Exact inequalities behind Proposition 3 of README.md, and direct checks on small graphs. Under a minute. Run from this folder: python double_deletions.py

Notation: S(t) = S0 + t S1 + t^2 S2 + ... is the Schur complement of (1+t)D - A on the terminals, G the pseudo-inverse of S0,
b = S1 1, a = 1'S1 1 = 2m, and C the sum of (log det)' at t = 0 over the two gadget interiors. Then
    K = const + C + tr(G S1) + (1'S2 1 - b'G b)/a,
where const depends only on H. The rest H enters through p, q >= 0 (S0), two eigenvalues l1, l2 >= 0 of its part of S1, and a = 44 + 2|E(H)|."""
from itertools import combinations
import networkx as nx, sympy as sp
from gadget import gadget, profile, value
if not __debug__: raise SystemExit("Run without -O: the assertions are the checks.")
p, q = sp.symbols("p q"); J, one = sp.ones(4), sp.ones(4, 1); poly = lambda e: sp.Poly(sp.expand(e), p, q)
W = sp.Matrix([[p + 2*q, -p, -q, -q], [-p, p + 2*q, -q, -q], [-q, -q, p + 2*q, -p], [-q, -q, -p, p + 2*q]])
FIXED = gadget("", "abcd", 0)[:11]; PY = FIXED.index(("p", "y")); v1, v2, v3 = (sp.Matrix(v) for v in ([1, 1, -1, -1], [1, -1, 0, 0], [0, 0, 1, -1]))


def response(side, k):
    """(log det)' at 0, S0, S1 and 1'S2 1 for the gadget without its k-th fixed edge."""
    V = "abcdxyzp"; A = sp.zeros(8)
    for i, e in enumerate(gadget("", "abcd", side)):
        if i != k: u, v = map(V.index, e); A[u, v] = A[v, u] = 1
    D = sp.diag(*[sum(A[i, :]) for i in range(8)]); L = D - A; B, X, E = L[:4, 4:], L[4:, 4:].inv(), D[4:, 4:]
    return (X*E).trace(), L[:4, :4] - B*X*B.T, D[:4, :4] + B*X*E*X*B.T, -sum(B*X*E*X*E*X*B.T)


def terms(g, h):
    """Common denominator d(p,q) and d times: v1'G v1, (v2'G v2 + v3'G v3)/2, C + tr(G S1), 1'S2 1 - b'G b."""
    M = g[1] + h[1] + W + J; S1 = g[2] + h[2]; b = S1*one; assert sum(b) == 44; F = sp.Rational(44, 16)
    d = poly(M.det(method="berkowitz")); N = M.adjugate().applyfunc(sp.expand); f = lambda v: (v.T*N*v)[0]      # G = M^-1 - J/16
    return d, poly(f(v1)), poly((f(v2) + f(v3))/2), poly((N*S1).trace() + d.as_expr()*(g[0] + h[0] - F)), poly(d.as_expr()*(g[3] + h[3] + 44*F) - f(b))


def inequalities():
    R = {(s, k): response(s, k) for s in (0, 1) for k in range(11)}; z = terms(R[0, PY], R[0, PY]); n = 0
    for i in range(11):
        for j in range(11):
            y = terms(R[0, i], R[1, j]); d = [y[r]*z[0] - z[r]*y[0] for r in range(1, 5)]; last = d[3] + 44*d[2]
            assert all(c > 0 for w in (y[0], z[0]) for c in w.coeffs()) and all(c >= 0 for w in (*d[:3], last) for c in w.coeffs()) and last.eval({p: 0, q: 0}) > 0; n += 1
    print("PASS ", n, "deletion types: all four expressions have nonnegative coefficients, and the last a positive constant term")


def direct(name, H):
    """The whole of D2, in exact fractions, without the formula."""
    G = [nx.Graph(gadget("1", "abcd", 0) + gadget("2", "abcd", s) + H) for s in (0, 1)]; ids = {v: i for i, v in enumerate(G[0])}
    def F(g, i, j):
        cut = {frozenset(gadget("1", "abcd", 0)[i]), frozenset(gadget("2", "abcd", 0)[j])}
        return value(len(ids), [(ids[u], ids[v]) for u, v in g.edges if frozenset((u, v)) not in cut])
    X, Y = (nx.utils.flatten([[F(g, i, j) for j in range(11)] for i in range(11)]) for g in G); a, b = (profile(g, 2) for g in G)
    from collections import Counter
    assert all(profile(G[0], r) == profile(G[1], r) for r in (0, 1)) and a - Counter(X) == b - Counter(Y) and X[12*PY] == min(X) < min(Y) and a != b
    print("PASS ", name, "| order", len(ids), "| min Y - min X =", min(Y) - min(X))


if __name__ == "__main__":
    inequalities(); ab, cross = [("a", "b"), ("c", "d")], [(u, v) for u in "ab" for v in "cd"]
    for name, H in {"no edges": [], "ab, cd": ab, "ac, ad, bc, bd": cross, "all six": ab + cross, "one common neighbour": [(v, "s") for v in "abcd"], "two common neighbours": [(v, s) for v in "abcd" for s in ("s0", "s1")]}.items(): direct(name, H)
