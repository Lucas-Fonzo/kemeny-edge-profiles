"""Valida nucleo.py contra tempos de chegada resolvidos em fracoes (terceiro metodo)."""
from nucleo import *
import random, time, sympy as sp, networkx as nx
from fractions import Fraction as Q
assert sp.isprime(P1) and sp.isprime(P2) and 11**9 < P2 < P1 and P1*P1 < 2**63
def K_chegada(n, E):
    """Media de H(0,y) pela estacionaria, resolvendo H(.,y) por eliminacao racional."""
    A = [set() for _ in range(n)]
    for i, j in E: A[i].add(j); A[j].add(i)
    g = nx.Graph(E); g.add_nodes_from(range(n))
    if not nx.is_connected(g): return None
    V = 2*len(E); tot = Q(0)
    for y in range(1, n):
        idx = [i for i in range(n) if i != y]
        M = [[Q(int(i == j)) - (Q(1, len(A[i])) if j in A[i] else 0) for j in idx] + [Q(1)] for i in idx]
        for c in range(n-1):
            r = next(r for r in range(c, n-1) if M[r][c]); M[c], M[r] = M[r], M[c]
            iv = 1/M[c][c]; M[c] = [z*iv for z in M[c]]
            for r in range(n-1):
                if r != c and M[r][c]:
                    f = M[r][c]; M[r] = [u-f*v for u, v in zip(M[r], M[c])]
        tot += Q(len(A[y]), V)*M[idx.index(0)][-1]
    return tot
if __name__ == '__main__':
    rnd = random.Random(7); con = des = 0
    for t in range(240):
        n = rnd.choice([6, 9, 10, 11, 11, 11]); q = rnd.choice([.18, .3, .5, .8])
        E = [(j, i) for i in range(n) for j in range(i) if rnd.random() < q]
        x = sum(1 << (i*(i-1)//2+j) for j, i in E); k = K_chegada(n, E)
        for p in (P1, P2):
            v = int(kmods(np.array([x]), n, p)[0])
            assert v == (-1 if k is None else k.numerator*pow(k.denominator, -1, p) % p), (n, E, k, v)
        g = nx.Graph(E); g.add_nodes_from(range(n)); c = int(classes(np.array([x]), n)[0])
        assert (c > 0) == (k is not None and nx.diameter(g) <= 2)
        perm = list(range(n)); rnd.shuffle(perm)
        y = sum(1 << (max(a, b)*(max(a, b)-1)//2+min(a, b)) for a, b in ((perm[i], perm[j]) for i, j in E))
        o = np.empty(2, np.int64); invariantes(np.array([x, y]), n, o); assert o[0] == o[1]
        con += k is not None; des += k is None
    print('K por tempos de chegada = K mod p; diametro; invariancia: OK  conexos', con, 'desconexos', des)
    xs = np.random.default_rng(1).integers(0, 1 << 55, 2_000_000)
    for nome, f in [('K', lambda: kmods(xs, 11, P1)), ('classes', lambda: classes(xs, 11)), ('hash', lambda: invariantes(xs, 11, np.empty(len(xs), np.int64)))]:
        t = time.time(); f(); print(nome, 'us/grafo', round((time.time()-t)/2, 3))
