"""Busca independente: agrupa por (m, K mod p1, K mod p2) e depois por D1 mod p1 e mod p2."""
from nucleo import *
from collections import defaultdict
from itertools import combinations
@njit(parallel=True, cache=True)
def empacota(k):
    out = np.empty(len(k), np.int64)
    for i in prange(len(k)): out[i] = (k[i] << 27) | i     # k < 2^32, i < 2^27
    return out
@njit(cache=True)
def repetidos(a, desl):
    n = 0; ant = -1
    for i in range(len(a)):
        v = a[i]; h = v >> desl
        if h == ant or (i+1 < len(a) and a[i+1] >> desl == h):
            a[n] = v & ((1 << desl)-1); n += 1
        ant = h
    return n
def busca(xs, n, m):
    """Devolve (triados, empates em (m,K), grupos empatados em D1). Todos os grafos tem m arestas."""
    assert len(xs) < 1 << 27
    k = kmods(xs, n, P1); assert k.min() != -2
    con = np.nonzero(k >= 0)[0] if k.min() < 0 else None
    if con is not None: xs = xs[con]; k = k[con]
    a = empacota(k); del k; a.sort(); c = repetidos(a, 27); ys = xs[a[:c]]; del a
    if not len(ys): return 0, 0, []
    g = defaultdict(list)
    for x, u, v in zip(ys.tolist(), kmods(ys, n, P1).tolist(), kmods(ys, n, P2).tolist()): g[u, v].append(x)
    zs = np.array([x for h in g.values() if len(h) > 1 for x in h], np.int64)
    if not len(zs): return len(ys), 0, []
    d = defaultdict(list)
    for i in range(0, len(zs), 200000):
        b = zs[i:i+200000]
        for x, u, v, r, s in zip(b.tolist(), kmods(b, n, P1).tolist(), kmods(b, n, P2).tolist(), baralhos(b, n, m, P1), baralhos(b, n, m, P2)):
            d[u, v, r.tobytes(), s.tobytes()].append(x)
    return len(ys), len(zs), [h for h in d.values() if len(h) > 1]
def d2(x, n):
    e = [k for k in range(n*(n-1)//2) if x >> k & 1]
    c = np.array([x ^ (1 << a) ^ (1 << b) for a, b in combinations(e, 2)], np.int64)
    return tuple(tuple(sorted(kmods(c, n, p).tolist())) for p in (P1, P2))
def separacoes(gr, n):
    s = []; pares = 0
    for h in gr:
        t = [d2(x, n) for x in h]
        for i, j in combinations(range(len(h)), 2):
            pares += 1
            if t[i] != t[j]: s.append((h[i], h[j]))
    return pares, s
def g6(x, n):
    b = [(x >> k) & 1 for k in range(n*(n-1)//2)]; b += [0]*(-len(b) % 6)
    return chr(63+n)+''.join(chr(63+int(''.join(map(str, b[i:i+6])), 2)) for i in range(0, len(b), 6))
