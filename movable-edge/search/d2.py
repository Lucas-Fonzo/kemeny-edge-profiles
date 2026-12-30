"""D2 dos empates em (K,D1): acha os pares separadores e confirma com fracoes exatas. Uso: python d2.py ORDEM PASTA [conexos esperados]"""
import sys, json, glob, csv, numpy as np
from itertools import combinations
from collections import Counter, defaultdict
from fractions import Fraction
from numba import njit, prange
P1, P2 = 3037000493, 3037000453
@njit(cache=True)
def inv(a, p):
    r0, r1, s0, s1 = p, a, 0, 1
    while r1: q = r0//r1; r0, r1 = r1, r0-q*r1; s0, s1 = s1, s0-q*s1
    return s0 % p
@njit(cache=True)
def conexo(a, n):
    c = 1
    while True:
        y = c
        for i in range(n):
            if c >> i & 1: y |= a[i]
        if y == c: return c == (1 << n)-1
        c = y
@njit(cache=True)
def kmod(a, n, p):
    """K = soma X_ii d_i - d'Xd/2m, X = inversa da laplaciana aterrada no ultimo vertice. -1: desconexo; -2: pivo nulo mod p (raro)."""
    if not conexo(a, n): return -1
    k = n-1; M = np.zeros((k, 2*k), np.int64); d = np.zeros(n, np.int64)
    for i in range(n):
        for j in range(n): d[i] += a[i] >> j & 1
    for i in range(k):
        for j in range(k): M[i, j] = p-1 if a[i] >> j & 1 else 0
        M[i, i] = d[i]; M[i, k+i] = 1
    for q in range(k):
        if M[q, q] == 0: return -2
        v = inv(M[q, q], p)
        for j in range(2*k): M[q, j] = M[q, j]*v % p
        for i in range(k):
            if i != q and M[i, q]:
                f = p-M[i, q]
                for j in range(2*k): M[i, j] = (M[i, j]+f*M[q, j]) % p
    t = 0; g = 0
    for i in range(k):
        t = (t+M[i, k+i]*d[i]) % p
        for j in range(k): g = (g+M[i, k+j]*(d[i]*d[j])) % p
    return (t-g*inv(d.sum() % p, p)) % p
@njit(cache=True)
def linhas(e, n, a):
    a[:] = 0
    for i, j in e: a[i] |= 1 << j; a[j] |= 1 << i
@njit(parallel=True, cache=True)
def perfis(E, n, p):
    """Para cada grafo: K, D1 ordenado, D2 ordenado, mod p."""
    N, m = E.shape[0], E.shape[1]; o1 = np.empty((N, m+1), np.int64); o2 = np.empty((N, m*(m-1)//2), np.int64)
    for g in prange(N):
        a = np.zeros(n, np.int64); linhas(E[g], n, a); o1[g, 0] = kmod(a, n, p); z = 0
        for s in range(m):
            i, j = E[g, s]; a[i] ^= 1 << j; a[j] ^= 1 << i; o1[g, s+1] = kmod(a, n, p)
            for t in range(s):
                u, v = E[g, t]; a[u] ^= 1 << v; a[v] ^= 1 << u; o2[g, z] = kmod(a, n, p); z += 1; a[u] ^= 1 << v; a[v] ^= 1 << u
            a[i] ^= 1 << j; a[j] ^= 1 << i
        o1[g, 1:].sort(); o2[g].sort()
    return o1, o2
def arestas(x, r, q):
    e = [(j, i) for i in range(q) for j in range(i) if x >> (i*(i-1)//2+j) & 1]
    return e+[(i, q) for i in range(q) if r >> 12 >> i & 1]+[(i, q+1) for i in range(q+1) if r >> i & 1]
def exato(e, n):
    a = [0]*n
    for i, j in e: a[i] |= 1 << j; a[j] |= 1 << i
    if not conexo(np.array(a, np.int64), n): return None
    k = n-1; d = [bin(v).count('1') for v in a]; M = [[Fraction(d[i] if i == j else -(a[i] >> j & 1)) for j in range(k)]+[Fraction(i == j) for j in range(k)] for i in range(k)]
    for q in range(k):
        v = 1/M[q][q]; M[q] = [x*v for x in M[q]]
        for i in range(k):
            if i != q and M[i][q]: f = M[i][q]; M[i] = [x-f*y for x, y in zip(M[i], M[q])]
    return sum(M[i][k+i]*d[i] for i in range(k))-sum(M[i][k+j]*d[i]*d[j] for i in range(k) for j in range(k))/sum(d)
def tira(e, *z): return [x for i, x in enumerate(e) if i not in z]
def g6(e, n):
    s = set(e); b = [int((j, i) in s) for i in range(n) for j in range(i)]; b += [0]*(-len(b) % 6); return chr(63+n)+''.join(chr(63+int(''.join(map(str, b[i:i+6])), 2)) for i in range(0, len(b), 6))
if __name__ == '__main__':
    n, pasta = int(sys.argv[1]), sys.argv[2]; T = Counter(); seps = []; F = defaultdict(list)
    for f in glob.glob(f'{pasta}/m*_*de*.json'): r = json.load(open(f)); F[r['m']].append(r)
    for m, L in sorted(F.items()):
        assert sorted(r['passada'] for r in L) == list(range(L[0]['passadas'])) and len({r['codigo'] for r in L}) == 1; c = sum(r['distintos'] for r in L); T['conexos'] += c; T['empates_K'] += sum(r['empates_K']-r['repetidos'] for r in L); G = defaultdict(list)
        for r in L:
            for h, x, s in r['empates_D1']: G[h].append(arestas(x, s, n-2))
        gr = [g for g in G.values()]; assert all(len(g) > 1 for g in gr); E = [e for g in gr for e in g]
        if not E: continue
        A = np.array(E, np.int64); o = [perfis(A, n, p) for p in (P1, P2)]; ruim = [(z[0] == -2).any() or (z[1] == -2).any() for z in o]; assert not any(ruim), 'pivo nulo: usar outro primo'; i = 0; antes = len(seps)
        for g in gr:
            I = range(i, i+len(g)); i += len(g); T['grupos'] += 1
            assert all((z[0][a] == z[0][I[0]]).all() for z in o for a in I), 'grupo com K ou D1 diferente'
            for a, b in combinations(I, 2):
                T['pares'] += 1
                if any((z[1][a] != z[1][b]).any() for z in o): seps.append((m, E[a], E[b], int((o[0][1][a] == -1).sum()), int((o[0][1][b] == -1).sum())))
        print(f'm={m}: {c} conexos, {len(gr)} grupos, {len(seps)-antes} separadores', flush=True)
    print(dict(T), 'separadores', len(seps), dict(sorted(Counter(s[0] for s in seps).items()))); json.dump(seps, open(f'{pasta}/separadores.json', 'w'))
    if len(sys.argv) > 3: assert T['conexos'] == int(sys.argv[3]), 'total de conexos diferente'; print('PASS total de conexos')
