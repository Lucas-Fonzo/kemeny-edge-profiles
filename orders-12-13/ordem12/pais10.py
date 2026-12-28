"""Todos os grafos de ordem 10 (conexos do catalogo + complementos conexos dos desconexos), por numero de arestas."""
import gzip, sys, numpy as np
from pathlib import Path
from nucleo12 import linhas, njit
@njit
def comp_desconexo(xs):
    o = np.zeros(len(xs), np.bool_); a = np.zeros(10, np.int64)
    for i in range(len(xs)):
        linhas(xs[i] ^ ((1 << 45)-1), 10, a); v = 1; f = 1
        while f:
            z = 0
            for j in range(10):
                if (f >> j) & 1: z |= a[j]
            f = z & ~v; v |= z
        o[i] = v != 1023
    return o
a = np.frombuffer(gzip.open('../graph10c.g6.gz').read(), np.uint8).reshape(-1, 10); x = np.zeros(len(a), np.int64)
for k in range(45): x |= ((a[:, 1+k//6].astype(np.int64)-63) >> (5-k % 6) & 1) << k
x = np.r_[x, x[comp_desconexo(x)] ^ ((1 << 45)-1)]; assert len(x) == 12005168
m = np.zeros(len(x), np.int8)
for k in range(45): m += (x >> k & 1).astype(np.int8)
D = Path(sys.argv[1]); D.mkdir(parents=True, exist_ok=True)
for e in range(46): x[m == e].tofile(D/f'm{e}.bin')
print('ordem 10:', len(x))
