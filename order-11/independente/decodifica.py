"""Decodificador sparse6 incremental proprio: le o catalogo e grava as mascaras por numero de arestas."""
import gzip, os, sys, time
import numpy as np
from numba import njit
@njit(cache=True)
def linhas_s6(d, x, out, ms):
    """x: mascara anterior. Devolve (n_registros, ultima mascara)."""
    p = k = 0
    while p < len(d):
        if d[p] == 58:                       # ':' reinicia
            if d[p+1] != 63+11: return -1, x
            x = 0; p += 2
        elif d[p] == 59: p += 1              # ';' diferenca simetrica
        else: return -2, x
        q = p
        while d[q] != 10: q += 1
        nb = 6*(q-p); v = 0; b = 0
        while b+5 <= nb and v < 11:
            w = 0
            for t in range(b, b+5):
                w = 2*w + ((d[p+t//6]-63) >> (5-t % 6) & 1)
            b += 5
            if w & 16: v += 1
            u = w & 15
            if u > v: v = u
            elif v < 11:
                if u == v: return -3, x
                x ^= 1 << (v*(v-1)//2+u)
        c = 0; y = x
        while y: y &= y-1; c += 1
        out[k] = x; ms[k] = c; k += 1; p = q+1
    return k, x
if __name__ == '__main__':
    src, dst = sys.argv[1:3]; os.makedirs(dst, exist_ok=True)
    fs = [open(f'{dst}/m{m}.bin', 'wb') for m in range(56)]; tot = np.zeros(56, np.int64)
    x = 0; t = time.time()
    with gzip.open(src) as g:
        while b := g.read(1 << 24):
            if b[-1] != 10: b += g.readline()
            d = np.frombuffer(b, np.uint8).astype(np.int64)
            n = b.count(b'\n'); out = np.empty(n, np.int64); ms = np.empty(n, np.int64)
            k, x = linhas_s6(d, x, out, ms); assert k == n, k
            o = np.argsort(ms, kind='stable'); c = np.bincount(ms, minlength=56); out = out[o]; i = 0
            for m in np.nonzero(c)[0]: out[i:i+c[m]].tofile(fs[m]); i += c[m]
            tot += c
    [f.close() for f in fs]; np.savetxt(f'{dst}/contagens.txt', tot, fmt='%d')
    print('registros', tot.sum(), 'segundos', round(time.time()-t, 1))
