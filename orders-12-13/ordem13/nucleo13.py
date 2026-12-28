"""Prototipo: grafos resistentes de ordem n (todo par com adjacencia + vizinhos comuns >= 3), gerados em dois passos.

nivel(G) = minimo, sobre pares, de adjacencia + vizinhos comuns. Tirar um vertice reduz o nivel em no maximo 1; logo
todo grafo de nivel 3 e ordem n vem de um de nivel >=2 e ordem n-1, que vem de um de nivel >=1 e ordem n-2.
Em cada passo o vertice novo maximiza o mesmo invariante de ordem12/nucleo12.py: repeticoes possiveis, omissoes nao.
"""
import os, sys
os.environ.setdefault('K12_THREADS', '5')
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'ordem12'))
from nucleo12 import (np, njit, prange, P, inv, mix, pop, linhas, cores, raiz, isomorfos, automorfismos, subconjuntos, kfilhos, kgeral)
@njit(cache=True)
def nivel(a, k):
    r = 99
    for i in range(k):
        for j in range(i):
            c = pop(a[i] & a[j])+((a[i] >> j) & 1)
            if c < r: r = c
    return r
@njit(cache=True)
def exigidos(a, k, t):
    """Vertices que o novo precisa tocar para o filho ter nivel t; -1 se impossivel."""
    R = 0
    for i in range(k):
        for j in range(i):
            c = pop(a[i] & a[j])+((a[i] >> j) & 1)
            if c < t-1: return -1
            if c == t-1: R |= (1 << i) | (1 << j)
    return R
@njit(cache=True)
def aceita(a, k, t, R, sub_, sz, d, c, w, G, img, e, L, ng):
    """Extensoes com |S|=sz e nivel >=t. ng: automorfismos ja calculados em G, ou -1. Devolve (n, ng)."""
    E0 = 0; E1 = 0
    for i in range(k):
        if d[i] > sz: return 0, ng
        if d[i] == sz: E0 |= 1 << i
        elif d[i] == sz-1: E1 |= 1 << i
    if R & E0 or pop(R) > sz: return 0, ng
    n = 0
    for S in sub_:
        if S & E0 or (S & R) != R: continue
        ok = True
        for i in range(k):
            if pop(a[i] & S)+((S >> i) & 1) < t: ok = False; break
        if not ok: continue
        if ng < 0: cores(a, k, 3, c, w); ng = automorfismos(a, k, c, G, img)
        for g in range(ng):
            z = 0
            for i in range(k):
                if (S >> i) & 1: z |= 1 << G[g, i]
            if z < S: ok = False; break
        if not ok: continue
        T = E0 | (E1 & S)
        if T:
            f = 0; Q = 0
            for i in range(k):
                if (S >> i) & 1: f += (d[i]+1)**2
            for i in range(k):
                if (T >> i) & 1:
                    h = sz*sz if (S >> i) & 1 else 0
                    for j in range(k):
                        if (a[i] >> j) & 1: h += (d[j]+((S >> j) & 1))**2
                    if h > f: ok = False; break
                    if h == f: Q |= 1 << i
            if not ok: continue
            if Q:
                for i in range(k): e[i] = a[i] | (((S >> i) & 1) << k)
                e[k] = S; cores(e, k+1, 3, c, w)
                for i in range(k):
                    if (Q >> i) & 1:
                        if c[i] > c[k]: ok = False; break
                        if c[i] < c[k]: Q &= ~(1 << i)
                if ok and Q:
                    h = raiz(e, k+1, k, c, w)
                    for i in range(k):
                        if (Q >> i) & 1 and raiz(e, k+1, i, c, w) > h: ok = False; break
                if not ok: continue
        L[n] = S; n += 1
    return n, ng
@njit(cache=True)
def poe(a, k, S, b):
    for i in range(k): b[i] = a[i] | (((S >> i) & 1) << k)
    b[k] = S
@njit(parallel=True, cache=True)
def gera(xs, i0, q, m1, m, sA, pA, sB, pB, BL, cap, K, R_, cont, meio):
    """Filhos de nivel 3 com m arestas a partir de grafos xs de ordem q e m1 arestas. sA/pA e sB/pB: subconjuntos por tamanho."""
    iV = inv(2*m); mxA = 0; mxB = 0
    for s in range(q+1): mxA = max(mxA, pA[s+1]-pA[s])
    for s in range(q+2): mxB = max(mxB, pB[s+1]-pB[s])
    for b in prange((len(xs)+BL-1)//BL):
        a = np.zeros(q+2, np.int64); a2 = np.zeros(q+2, np.int64); d = np.zeros(q+2, np.int64); d2 = np.zeros(q+2, np.int64); c = np.zeros(q+3, np.int64); w = np.zeros(q+3, np.int64); e = np.zeros(q+3, np.int64)
        G = np.zeros((48, q), np.int64); G2 = np.zeros((48, q+1), np.int64); img = np.zeros(q+3, np.int64); L = np.empty(mxA, np.int64); L2 = np.empty(mxB, np.int64); o = np.empty(mxB, np.int64)
        W = np.empty((2, mxB, 2, q+1, q+2), np.int64); z = 0; base = b*cap; mei = 0
        for i in range(b*BL, min(len(xs), (b+1)*BL)):
            linhas(xs[i], q, a); R = exigidos(a, q, 2)
            if R < 0: continue
            ng = -1; dm = 0
            for v in range(q): d[v] = pop(a[v]); dm = max(dm, d[v])
            for s1 in range(max(2, dm), q+1):
                s2 = m-m1-s1
                if s2 < s1 or s2 > q+1: continue              # o segundo vertice novo tem grau >= o do primeiro
                n1, ng = aceita(a, q, 2, R, sA[pA[s1]:pA[s1+1]], s1, d, c, w, G, img, e, L, ng)
                for u in range(n1):
                    S1 = L[u]; poe(a, q, S1, a2); R2 = exigidos(a2, q+1, 3)
                    if R2 < 0: continue
                    mei += 1
                    for v in range(q+1): d2[v] = pop(a2[v])
                    n2, _ = aceita(a2, q+1, 3, R2, sB[pB[s2]:pB[s2+1]], s2, d2, c, w, G2, img, e, L2, -1)
                    if not n2: continue
                    kfilhos(a2, d2, q+1, m, L2, n2, iV, W, o)
                    for v in range(n2):
                        if z < cap: K[base+z] = o[v]; R_[base+z] = ((i0+i) << 23) | (S1 << 12) | L2[v]
                        z += 1
        cont[b] = z; meio[b] = mei
@njit(cache=True)
def neto(x, r, q, a, b, e):
    linhas(x, q, a); poe(a, q, (r >> 12) & 2047, b); poe(b, q+1, r & 4095, e)
@njit(parallel=True, cache=True)
def D1(xs, rs, q):
    n = q+2; out = np.empty(len(xs), np.int64); B = 32
    for b in prange((len(xs)+B-1)//B):
        a = np.zeros(n, np.int64); a2 = np.zeros(n, np.int64); e = np.zeros(n, np.int64); M = np.zeros((2, n, n+1), np.int64)
        for i in range(b*B, min(len(xs), (b+1)*B)):
            neto(xs[i], rs[i], q, a, a2, e); s = 0
            for u in range(n):
                for v in range(u):
                    if (e[u] >> v) & 1:
                        e[u] ^= 1 << v; e[v] ^= 1 << u; s += mix(kgeral(e, n, M)+0x1234567); e[u] ^= 1 << v; e[v] ^= 1 << u
            out[i] = s
    return out
@njit(parallel=True, cache=True)
def novos(xs, rs, ini, q):
    n = q+2; out = np.zeros(len(xs), np.uint8)
    for g in prange(len(ini)-1):
        l = ini[g+1]-ini[g]; E = np.zeros((l, n), np.int64); C = np.zeros((l, n), np.int64); a = np.zeros(n, np.int64); b = np.zeros(n, np.int64); c = np.zeros(n, np.int64); t = np.zeros(n, np.int64); img = np.zeros(n, np.int64)
        for i in range(l):
            neto(xs[ini[g]+i], rs[ini[g]+i], q, a, b, E[i])
            for v in range(n): C[i, v] = raiz(E[i], n, v, c, t)
            novo = True
            for j in range(i):
                if out[ini[g]+j] and isomorfos(E[i], E[j], n, C[i], C[j], img): novo = False; break
            out[ini[g]+i] = novo
    return out
def tabela(k):
    s = subconjuntos(k); return np.concatenate(s), np.r_[0, np.cumsum([len(v) for v in s])]
