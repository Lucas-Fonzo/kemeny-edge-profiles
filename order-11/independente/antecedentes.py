"""Confere, com metodo proprio (det(L+tD) mod 2^89-1), a familia de Whitney e os grafos de ordem 16."""
from itertools import combinations, product
from collections import Counter
from fractions import Fraction as Q
import numpy as np
p = 2**89-1
def Ks(n, listas):
    """K mod p em lote; None se desconexo. p > 16^14, logo nenhum pivo legitimo se anula."""
    B = len(listas); M = np.zeros((3, n, n, B), object)
    for b, E in enumerate(listas):
        for i, j in E:
            M[0, i, j, b] = M[0, j, i, b] = -1
            for t in (0, 1): M[t, i, i, b] += 1; M[t, j, j, b] += 1
    V = np.array([2*len(E) for E in listas], object); s = np.zeros(B, object); ok = np.ones(B, bool)
    for k in range(n-1):
        P = M[:, k, k] % p; ok &= P[0] != 0
        i0 = np.array([pow(int(x), -1, p) if x else 0 for x in P[0]], object)
        q1 = P[1]*i0 % p; q2 = P[2]*i0 % p; s = s+q1; r = M[:, k, k+1:].copy()
        g = r*i0 % p; f = [g[0], (g[1]-g[0]*q1) % p, (g[2]-g[1]*q1+g[0]*(q1*q1-q2)) % p]
        for t in range(3):
            M[t, k+1:, k+1:] = (M[t, k+1:, k+1:]-sum(f[a][:, None]*r[t-a][None, :] for a in range(t+1))) % p
    u = M[:, n-1, n-1] % p; assert all(u[1][ok] == V[ok])
    return [int((u[2][b]*pow(int(V[b]), -1, p)+s[b]) % p) if ok[b] else None for b in range(B)]
def perfil(n, E, r): return Counter(Ks(n, [[e for e in E if e not in c] for c in combinations(E, r)]))
md = lambda s: (lambda q: q.numerator*pow(q.denominator, -1, p) % p)(Q(s))
soma = lambda c: sum(k*v for k, v in c.items() if k is not None) % p
# familia de Whitney
M0 = [(0,4),(0,6),(0,9),(2,6),(2,8),(4,8),(4,9)]
sw = {8: 9, 9: 8}
for t, d in product(range(4), (0, 1)):
    cop = [tuple(x if x > 7 else x+1 for x in e) for e in M0]; n = 10+t
    P = [(x, 10+i) for i in range(t) for x in (8, 9)] + [(8, 9)]*d
    A = M0+cop+P; Bg = M0+[tuple(sw.get(x, x) for x in e) for e in cop]+P
    a, b = [[perfil(n, E, r) for r in range(3)] for E in (A, Bg)]
    assert a[:2] == b[:2] and a[2] != b[2] and a[2][None] == b[2][None] == 6+t and len(A) == 2*n-6+d
    if t == d == 0: assert (soma(b[2])-soma(a[2])) % p == md('19285439/68010800') and a[0] == {md('713/63'): 1}
print('Whitney: n=10..13, dois m por ordem: OK')
Vv = list(product(range(4), repeat=2)); idx = {v: i for i, v in enumerate(Vv)}
R = [(idx[u], idx[v]) for u, v in combinations(Vv, 2) if u[0] == v[0] or u[1] == v[1]]
S = [(idx[u], idx[v]) for u, v in combinations(Vv, 2) if ((u[0]-v[0]) % 4, (u[1]-v[1]) % 4) in {(1,0),(3,0),(0,1),(0,3),(1,1),(3,3)}]
co = lambda E: [e for e in combinations(range(16), 2) if e not in set(E)]
for X, Y, k0, k1, v, cs in [(R, S, '63/4', '2975/188', '11701/736', (24, 0)), (co(R), co(S), '117/8', '8321/568', '24653/1680', (72, 48))]:
    x, y = [[perfil(16, E, r) for r in range(3)] for E in (X, Y)]
    assert x[0] == y[0] == {md(k0): 1} and x[1] == y[1] == {md(k1): len(X)} and (x[2][md(v)], y[2][md(v)]) == cs
print('Ordem 16: R/S e complementos: OK')
