"""Nucleo da busca de ordem n<=13 em diametro dois, por extensao de grafos de ordem n-1.

Filho C = H + vertice novo z com vizinhanca S. Aceita-se (H,S) quando z maximiza, em C, um invariante
(grau, soma dos quadrados dos graus vizinhos, cor refinada, invariante com raiz). Todo C de diametro dois e gerado ao menos uma vez:
tome w maximo; C-w esta no catalogo. Empates podem gerar C mais de uma vez, o que so cria empates falsos.
Automorfismos de H (lista possivelmente parcial) eliminam S que nao seja minimo; isso preserva o minimo da orbita.
K = tr(B M^-1) - b'M^-1 b/V, com z aterrado: M = L_H + diag(1_S), b = graus, B = diag(b).
Aritmetica em F_P com P > n^(n-2): menores da laplaciana de grafo conexo nunca se anulam.
"""
import os
import numpy as np
from numba import njit, prange, set_num_threads
set_num_threads(int(os.environ.get('K12_THREADS', 14)))
P = 562949953421231            # maior primo abaixo de 2^49 (conferido em testes12.py)
IP = 1.0/P
@njit(cache=True, inline='always')
def mul(a, b):
    r = a*b - np.int64(np.float64(a)*np.float64(b)*IP)*P    # produto modular com quociente em ponto flutuante
    if r < 0: r += P
    if r >= P: r -= P
    return r
@njit(cache=True, inline='always')
def sub(a, b):
    r = a-b
    return r+P if r < 0 else r
@njit(cache=True, inline='always')
def som(a, b):
    r = a+b
    return r-P if r >= P else r
@njit(cache=True)
def inv(a):
    r0, r1, s0, s1 = P, a, 0, 1
    while r1:
        q = r0//r1
        r0, r1 = r1, r0-q*r1
        s0, s1 = s1, s0-q*s1
    return s0+P if s0 < 0 else s0
@njit(cache=True, inline='always')
def mix(x):
    x = (x ^ (x >> 31))*0x3C79AC492BA7B653
    x = (x ^ (x >> 29))*0x1C69B3F74AC4AE35
    return x ^ (x >> 32)
@njit(cache=True)
def linhas(x, k, a):
    for i in range(k): a[i] = 0
    for i in range(1, k):
        r = (x >> (i*(i-1)//2)) & ((1 << i)-1); a[i] |= r
        for j in range(i):
            if (r >> j) & 1: a[j] |= 1 << i
@njit(cache=True, inline='always')
def pop(x):
    c = 0
    while x: x &= x-1; c += 1
    return c
@njit(cache=True)
def cores(a, n, rod, c, t):
    for i in range(n): c[i] = mix(pop(a[i])+977)
    for _ in range(rod):
        for i in range(n):
            s = 0; y = a[i]; j = 0
            while y:
                if y & 1: s += c[j]
                y >>= 1; j += 1
            t[i] = mix(c[i]*3+s)
        for i in range(n): c[i] = t[i]
@njit(cache=True)
def raiz(a, n, v, c, t):
    """Invariante do par (grafo, vertice v): refinamento com v individualizado."""
    for i in range(n): c[i] = mix(pop(a[i])+(5381 if i == v else 977))
    for _ in range(4):
        for i in range(n):
            s = 0; y = a[i]; j = 0
            while y:
                if y & 1: s += c[j]
                y >>= 1; j += 1
            t[i] = mix(c[i]*3+s)
        for i in range(n): c[i] = t[i]
    s = 0
    for i in range(n): s += mix(c[i]+7)
    return mix(s+11*c[v])
@njit(cache=True)
def isomorfos(a, b, n, ca, cb, img):
    """Teste exato por retrocesso; ca, cb: invariantes por vertice."""
    for i in range(n):
        x = 0
        for j in range(n): x += int(ca[j] == ca[i])-int(cb[j] == ca[i])
        if x: return False
    v = 0; img[0] = -1; usado = 0
    while v >= 0:
        if img[v] >= 0: usado &= ~(1 << img[v])
        w = img[v]+1; ok = False
        while w < n:
            if not (usado >> w) & 1 and cb[w] == ca[v]:
                ok = True
                for u in range(v):
                    if ((a[v] >> u) ^ (b[w] >> img[u])) & 1: ok = False; break
                if ok: break
            w += 1
        if not ok: img[v] = -1; v -= 1; continue
        img[v] = w; usado |= 1 << w
        if v == n-1: return True
        v += 1; img[v] = -1
    return False
@njit(cache=True)
def filho(x, S, k, e):
    linhas(x, k, e)
    for i in range(k): e[i] |= ((S >> i) & 1) << k
    e[k] = S
@njit(parallel=True, cache=True)
def novos(X, S, ini, k):
    """Em cada grupo [ini[g],ini[g+1]) marca 1 no primeiro representante de cada classe de isomorfismo."""
    out = np.zeros(len(X), np.uint8); n = k+1
    for g in prange(len(ini)-1):
        q = ini[g+1]-ini[g]; E = np.zeros((q, n), np.int64); C = np.zeros((q, n), np.int64); c = np.zeros(n, np.int64); t = np.zeros(n, np.int64); img = np.zeros(n, np.int64)
        for i in range(q):
            filho(X[ini[g]+i], S[ini[g]+i], k, E[i])
            for v in range(n): C[i, v] = raiz(E[i], n, v, c, t)
            novo = True
            for j in range(i):
                if out[ini[g]+j] and isomorfos(E[i], E[j], n, C[i], C[j], img): novo = False; break
            out[ini[g]+i] = novo
    return out
@njit(cache=True)
def automorfismos(a, k, c, G, img):
    """Preenche G com automorfismos nao triviais (no maximo len(G)); devolve quantos."""
    disc = True
    for i in range(k):
        for j in range(i):
            if c[i] == c[j]: disc = False
    if disc: return 0
    n = 0; v = 0; img[0] = -1; usado = 0
    while v >= 0:
        if img[v] >= 0: usado &= ~(1 << img[v])
        w = img[v]+1; ok = False
        while w < k:
            if not (usado >> w) & 1 and c[w] == c[v]:
                ok = True
                for u in range(v):
                    if ((a[v] >> u) ^ (a[w] >> img[u])) & 1: ok = False; break
                if ok: break
            w += 1
        if not ok: img[v] = -1; v -= 1; continue
        img[v] = w; usado |= 1 << w
        if v == k-1:
            triv = True
            for u in range(k):
                if img[u] != u: triv = False; break
            if not triv:
                for u in range(k): G[n, u] = img[u]
                n += 1
                if n == len(G): return n
        else: v += 1; img[v] = -1
    return n
def subconjuntos(k):
    """Subconjuntos de {0..k-1} por tamanho, em ordem de bits invertidos (prefixos baixos contiguos)."""
    r = sorted(range(1 << k), key=lambda s: int(format(s, f'0{k}b')[::-1], 2))
    return [np.array([s for s in r if bin(s).count('1') == t], np.int64) for t in range(k+1)]
@njit(cache=True)
def aceitos(x, k, sub_, sz, a, d, c, t, G, img, e, L, dia=True):
    """Extensoes aceitas de H (mascara x, k vertices) com |S|=sz. Escreve S em L e devolve a quantidade."""
    linhas(x, k, a); full = (1 << k)-1; E0 = 0; E1 = 0
    for i in range(k):
        d[i] = pop(a[i])
        if d[i] > sz: return 0
        if d[i] == sz: E0 |= 1 << i
        if d[i] == sz-1: E1 |= 1 << i
    R = 0                                   # vertices que precisam estar em S
    if not dia:                             # modo de controle: basta o filho ser conexo
        nc = 0; r = full
        while r:
            v = r & -r; f = v
            while f:
                z = 0
                for i in range(k):
                    if (f >> i) & 1: z |= a[i]
                f = z & ~v; v |= z
            e[nc] = v; nc += 1; r &= ~v
        comp = e[:nc].copy()
    for i in range(k if dia else 0):
        for j in range(i):
            if not ((a[i] >> j) & 1) and not (a[i] & a[j]): R |= (1 << i) | (1 << j)
    if R & E0 or pop(R) > sz: return 0
    cores(a, k, 3, c, t); ng = automorfismos(a, k, c, G, img); n = 0
    for S in sub_:
        if S & E0 or (S & R) != R: continue
        ok = True; y = full & ~S if dia else 0; i = 0
        if not dia:
            for v in comp:
                if not (v & S): ok = False; break
            if not ok: continue
        while y:
            if y & 1 and not (a[i] & S): ok = False; break
            y >>= 1; i += 1
        if not ok: continue
        for g in range(ng):
            z = 0
            for i in range(k):
                if (S >> i) & 1: z |= 1 << G[g, i]
            if z < S: ok = False; break
        if not ok: continue
        T = E0 | (E1 & S)
        if T:
            f = 0
            for i in range(k):
                if (S >> i) & 1: f += (d[i]+1)**2
            Q = 0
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
                e[k] = S; cores(e, k+1, 3, c, t)
                for i in range(k):
                    if (Q >> i) & 1:
                        if c[i] > c[k]: ok = False; break
                        if c[i] < c[k]: Q &= ~(1 << i)
                if ok and Q:
                    h = raiz(e, k+1, k, c, t)
                    for i in range(k):
                        if (Q >> i) & 1 and raiz(e, k+1, i, c, t) > h: ok = False; break
                if not ok: continue
        L[n] = S; n += 1
    return n
@njit(cache=True)
def kfilhos(a, d, k, m, L, n, iV, W, out):
    """K mod P dos n filhos de H com conjuntos L (prefixos baixos contiguos), eliminando por niveis com inversao em lote.
    W: rascunho (2, cap, 2, k, k+1)."""
    A = W[0]; Bm = W[1]; na = 1
    for i in range(k):
        for j in range(k): A[0, 0, i, j] = P-1 if (a[i] >> j) & 1 else 0; A[0, 1, i, j] = 0
        A[0, 0, i, i] = d[i]; A[0, 1, i, i] = d[i]; A[0, 0, i, k] = d[i]
    ac = np.zeros((2, n), np.int64); no = np.zeros(n, np.int64); nv = np.empty(n, np.int64); pai = np.empty(n, np.int64)
    bit = np.empty(n, np.int64); pr = np.empty(n+1, np.int64); iv = np.empty(n, np.int64); ac2 = np.empty((2, n), np.int64)
    for q in range(k):
        nb = 0
        for z in range(n):
            s = (L[z] >> q) & 1
            if z == 0 or no[z] != no[z-1] or s != ((L[z-1] >> q) & 1): pai[nb] = no[z]; bit[nb] = s; nb += 1
            nv[z] = nb-1
        pr[0] = 1
        for b in range(nb): pr[b+1] = mul(pr[b], som(A[pai[b], 0, q, q], bit[b]))
        r = inv(pr[nb])
        for b in range(nb-1, -1, -1):
            iv[b] = mul(r, pr[b]); r = mul(r, som(A[pai[b], 0, q, q], bit[b]))
        for b in range(nb):
            F = A[pai[b]]; H = Bm[b]; s = bit[b]; v = iv[b]
            p1 = som(F[1, q, q], s); y = som(F[0, q, k], s)
            ac2[0, b] = som(ac[0, pai[b]], mul(p1, v)); ac2[1, b] = som(ac[1, pai[b]], mul(mul(y, y), v))
            for i in range(q+1, k):
                u0 = F[0, q, i]; u1 = F[1, q, i]
                f0 = mul(u0, v); f1 = mul(sub(u1, mul(f0, p1)), v)
                H[0, i, k] = sub(F[0, i, k], mul(f0, y))
                for j in range(i, k):
                    w0 = F[0, q, j]
                    H[0, i, j] = sub(F[0, i, j], mul(f0, w0))
                    H[1, i, j] = sub(F[1, i, j], som(mul(f0, F[1, q, j]), mul(f1, w0)))
        for b in range(nb): ac[0, b] = ac2[0, b]; ac[1, b] = ac2[1, b]
        for z in range(n): no[z] = nv[z]
        A, Bm = Bm, A
    for z in range(n): out[z] = sub(ac[0, no[z]], mul(ac[1, no[z]], iV))
@njit(cache=True)
def kgeral(a, n, M):
    """K mod P de um grafo qualquer, vertice n-1 aterrado; -1 se desconexo. M: (2, n, n+1)."""
    k = n-1; V = 0
    for i in range(k):
        g = pop(a[i])
        for j in range(k): M[0, i, j] = P-1 if (a[i] >> j) & 1 else 0; M[1, i, j] = 0
        M[0, i, i] = g; M[1, i, i] = g; M[0, i, k] = g; V += g
    V += pop(a[k]); s = 0; w = 0
    for q in range(k):
        if M[0, q, q] == 0: return -1
        v = inv(M[0, q, q]); p1 = M[1, q, q]; y = M[0, q, k]
        s = som(s, mul(p1, v)); w = som(w, mul(mul(y, y), v))
        for i in range(q+1, k):
            u0 = M[0, q, i]; u1 = M[1, q, i]
            if u0 == 0 and u1 == 0: continue
            f0 = mul(u0, v); f1 = mul(sub(u1, mul(f0, p1)), v); M[0, i, k] = sub(M[0, i, k], mul(f0, y))
            for j in range(i, k):
                w0 = M[0, q, j]
                M[0, i, j] = sub(M[0, i, j], mul(f0, w0)); M[1, i, j] = sub(M[1, i, j], som(mul(f0, M[1, q, j]), mul(f1, w0)))
    return sub(s, mul(w, inv(V)))
@njit(parallel=True, cache=True)
def Ks(xs, Ss, k):
    out = np.empty(len(xs), np.int64); B = 256
    for b in prange((len(xs)+B-1)//B):
        e = np.zeros(k+1, np.int64); M = np.zeros((2, k+1, k+2), np.int64)
        for i in range(b*B, min(len(xs), (b+1)*B)): filho(xs[i], Ss[i], k, e); out[i] = kgeral(e, k+1, M)
    return out
@njit(parallel=True, cache=True)
def D1(xs, Ss, k):
    """Resumo de 64 bits do multiconjunto D1 (soma de valores misturados, independente da ordem)."""
    out = np.empty(len(xs), np.int64); B = 32
    for b in prange((len(xs)+B-1)//B):
        e = np.zeros(k+1, np.int64); M = np.zeros((2, k+1, k+2), np.int64)
        for i in range(b*B, min(len(xs), (b+1)*B)):
            filho(xs[i], Ss[i], k, e); s = 0
            for u in range(k+1):
                for v in range(u):
                    if (e[u] >> v) & 1:
                        e[u] ^= 1 << v; e[v] ^= 1 << u
                        s += mix(kgeral(e, k+1, M)+0x1234567)
                        e[u] ^= 1 << v; e[v] ^= 1 << u
            out[i] = s
    return out
