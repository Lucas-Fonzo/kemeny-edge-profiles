"""TODOS os grafos de ordem 8, 9 ou 10 (conexos do catalogo + complementos conexos dos desconexos), por numero de arestas. Uso: python entradas.py n SAIDA"""
import gzip, sys, numpy as np
from pathlib import Path
n = int(sys.argv[1]); R = Path(__file__).resolve().parent.parent; E = n*(n-1)//2; b = gzip.open(R/'graph10c.g6.gz').read() if n == 10 else (R/f'graph{n}c.g6').read_bytes()
a = np.frombuffer(b.replace(b'\r', b''), np.uint8).reshape(-1, 2+(E+5)//6); x = np.zeros(len(a), np.int64)
for k in range(E): x |= (((a[:, 1+k//6].astype(np.int64)-63) >> (5-k % 6)) & 1) << k
def conexo(x):
    A = np.zeros((n, len(x)), np.int64); k = 0
    for i in range(1, n):
        for j in range(i): t = (x >> k) & 1; A[i] |= t << j; A[j] |= t << i; k += 1
    v = np.ones(len(x), np.int64)
    for _ in range(n):
        for i in range(n): v |= np.where((v >> i) & 1, A[i], 0)
    return v == (1 << n)-1
c = x ^ ((1 << E)-1); assert conexo(x[:1000]).all(); x = np.r_[x, c[~conexo(c)]]; assert len(x) == {8: 12346, 9: 274668, 10: 12005168}[n], len(x)       # OEIS A000088
m = sum(((x >> k) & 1).astype(np.int8) for k in range(E)); D = Path(sys.argv[2]); D.mkdir(parents=True, exist_ok=True)
for e in range(E+1): x[m == e].tofile(D/f'm{e}.bin')
print('ordem', n, len(x))
