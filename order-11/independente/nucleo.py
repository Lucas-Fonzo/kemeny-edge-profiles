"""Rotinas independentes da auditoria. Nao importa nenhum modulo do pacote auditado.

K e obtido de det(L+tD) mod t^3 sobre F_p, sem inverter a laplaciana aterrada.
det(L+tD)/det(D) = det(tI+I-P) = c1 t + c2 t^2 + ..., e K = c2/c1.
Os pivos sao razoes de menores principais (<= 11^9 < p), logo nao se anulam em grafo conexo.
Igualdade racional implica igualdade mod p: o filtro nunca perde um empate.
"""
import os
import numpy as np
from numba import njit, prange, set_num_threads
set_num_threads(int(os.environ.get('AUD_THREADS', 14)))
P1, P2 = 3037000493, 3037000453   # primos em (11^9, 2^31.5): conferidos em t_nucleo.py
N = 11

@njit(cache=True)
def linhas(x, n, a):
    for i in range(n): a[i] = 0
    for i in range(1, n):
        r = (x >> (i*(i-1)//2)) & ((1 << i) - 1)
        a[i] |= r
        for j in range(i):
            if (r >> j) & 1: a[j] |= 1 << i

@njit(cache=True)
def inv(a, p):
    r0, r1, s0, s1 = p, a, 0, 1
    while r1:
        q = r0 // r1
        r0, r1 = r1, r0 - q*r1
        s0, s1 = s1, s0 - q*s1
    return s0 % p

@njit(cache=True)
def kmod(a, n, p, M):
    """K mod p, ou -1 se desconexo. M: rascunho (n,n,3)."""
    V = 0
    for i in range(n):
        d = 0
        for j in range(n):
            e = (a[i] >> j) & 1
            d += e
            M[i, j, 0] = p-1 if e else 0
            M[i, j, 1] = 0; M[i, j, 2] = 0
        M[i, i, 0] = d; M[i, i, 1] = d
        V += d
    s = 0
    for k in range(n-1):
        p0 = M[k, k, 0]
        if p0 == 0: return -1
        i0 = inv(p0, p)
        p1 = M[k, k, 1]; p2 = M[k, k, 2]
        q1 = p1*i0 % p; q2 = p2*i0 % p
        s += q1
        # inverso da serie: i0*(1 - q1 t + (q1^2-q2) t^2)
        r2 = (q1*q1 - q2) % p
        for i in range(k+1, n):
            b0 = M[k, i, 0]; b1 = M[k, i, 1]; b2 = M[k, i, 2]
            if b0 == 0 and b1 == 0 and b2 == 0: continue
            f0 = b0*i0 % p; g1 = b1*i0 % p; g2 = b2*i0 % p
            f1 = (g1 - f0*q1) % p
            f2 = ((g2 - g1*q1) % p + f0*r2) % p
            for j in range(i, n):
                c0 = M[k, j, 0]; c1 = M[k, j, 1]; c2 = M[k, j, 2]
                M[i, j, 0] = (M[i, j, 0] - f0*c0) % p
                M[i, j, 1] = (M[i, j, 1] - f0*c1 % p - f1*c0 % p) % p
                M[i, j, 2] = (M[i, j, 2] - f0*c2 % p - f1*c1 % p - f2*c0 % p) % p
    u = M[n-1, n-1]
    if u[0] != 0 or u[1] != V: return -2   # invariante: c1/tau = V
    return (u[2]*inv(V, p) + s) % p

@njit(parallel=True, cache=True)
def kmods(xs, n, p):
    out = np.empty(len(xs), np.int64)
    B = 512
    for b in prange((len(xs)+B-1)//B):
        a = np.zeros(n, np.int64); M = np.zeros((n, n, 3), np.int64)
        for i in range(b*B, min(len(xs), (b+1)*B)):
            linhas(xs[i], n, a); out[i] = kmod(a, n, p, M)
    return out

@njit(parallel=True, cache=True)
def baralhos(xs, n, m, p):
    """D1 mod p ordenado (desconexao = -1)."""
    out = np.empty((len(xs), m), np.int64)
    for i in prange(len(xs)):
        a = np.zeros(n, np.int64); M = np.zeros((n, n, 3), np.int64); j = 0
        for k in range(n*(n-1)//2):
            if (xs[i] >> k) & 1:
                linhas(xs[i] ^ (1 << k), n, a); out[i, j] = kmod(a, n, p, M); j += 1
        out[i].sort()
    return out

@njit(parallel=True, cache=True)
def classes(xs, n):
    """0: diametro > 2, 1: diametro <= 2, 2: idem apos quaisquer duas remocoes.
    Diametro por expansao de vizinhanca; resistencia por contagem direta de caminhos."""
    out = np.empty(len(xs), np.uint8); full = (1 << n) - 1
    B = 2048
    for b in prange((len(xs)+B-1)//B):
        a = np.zeros(n, np.int64)
        for t in range(b*B, min(len(xs), (b+1)*B)):
            linhas(xs[t], n, a); c = 1
            for i in range(n):
                z = a[i] | (1 << i)
                for j in range(n):
                    if (a[i] >> j) & 1: z |= a[j]
                if z != full: c = 0; break
            if c:
                c = 2
                for i in range(n):
                    for j in range(i):
                        w = (a[i] >> j) & 1
                        for v in range(n): w += (a[i] >> v) & (a[j] >> v) & 1
                        if w < 3: c = 1
            out[t] = c
    return out

@njit(cache=True)
def mix(x):
    x = (x ^ (x >> 31)) * 0x3C79AC492BA7B653
    x = (x ^ (x >> 29)) * 0x1C69B3F74AC4AE35
    return x ^ (x >> 32)

@njit(cache=True)
def invariante(a, n):
    """Hash de 64 bits invariante por isomorfismo: refinamento de cores a partir de cada raiz."""
    tot = 0
    c = np.empty(n, np.int64); d = np.empty(n, np.int64); h = np.empty(n, np.int64)
    for r in range(n):
        for i in range(n): c[i] = 0x51ED270B if i == r else 0x2545F491
        for _ in range(4):
            for i in range(n): h[i] = mix(c[i])
            for i in range(n):
                s = 0; y = a[i]
                for j in range(n): s += h[j] * ((y >> j) & 1)
                d[i] = mix(c[i]*3 + s)
            c, d = d, c
        s = 0
        for i in range(n): s += mix(c[i] + 7)
        tot += mix(s + 11*c[r])
    return mix(tot)

@njit(parallel=True, cache=True)
def invariantes(xs, n, out):
    B = 2048
    for b in prange((len(xs)+B-1)//B):
        a = np.zeros(n, np.int64)
        for i in range(b*B, min(len(xs), (b+1)*B)):
            linhas(xs[i], n, a); out[i] = invariante(a, n)
