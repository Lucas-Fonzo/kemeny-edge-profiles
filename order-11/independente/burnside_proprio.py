"""Numero de grafos por arestas via indice de ciclos com mdc/mmc (sem percorrer orbitas)."""
from math import gcd, factorial
from fractions import Fraction as Q
from collections import Counter
def particoes(n, M=None):
    M = M or n
    if n == 0: yield (); return
    for k in range(min(n, M), 0, -1):
        for r in particoes(n-k, k): yield (k,)+r
def por_arestas(n):
    N = n*(n-1)//2; tot = [Q(0)]*(N+1)
    for p in particoes(n):
        cic = []
        for i, a in enumerate(p):
            cic += [a]*((a-1)//2) + ([a//2] if a % 2 == 0 else [])
            for b in p[:i]: cic += [a*b//gcd(a, b)]*gcd(a, b)
        assert sum(cic) == N; pol = [1]+[0]*N
        for c in cic:
            for k in range(N, c-1, -1): pol[k] += pol[k-c]
        z = 1
        for k, v in Counter(p).items(): z *= k**v*factorial(v)
        tot = [u+Q(w, z) for u, w in zip(tot, pol)]
    assert all(t.denominator == 1 for t in tot); return [int(t) for t in tot]
if __name__ == '__main__':
    h = por_arestas(11); print(sum(h), max(h)); assert sum(por_arestas(7)) == 1044
