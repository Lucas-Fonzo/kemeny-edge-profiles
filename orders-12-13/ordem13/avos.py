"""Grafos de ordem 9 ou 10 por numero de arestas (conexos do catalogo; os desconexos tem nivel 0 e nao servem)."""
import gzip, sys, numpy as np
from pathlib import Path
n = int(sys.argv[1]); b = gzip.open('../graph10c.g6.gz').read() if n == 10 else open('../graph9c.g6', 'rb').read(); b = b.replace(b'\r', b''); E = n*(n-1)//2; w = 2+(E+5)//6
a = np.frombuffer(b, np.uint8).reshape(-1, w); x = np.zeros(len(a), np.int64); m = np.zeros(len(a), np.int16)
for k in range(E): t = ((a[:, 1+k//6].astype(np.int64)-63) >> (5-k % 6)) & 1; x |= t << k; m += t.astype(np.int16)
D = Path(sys.argv[2]); D.mkdir(parents=True, exist_ok=True)
for e in range(E+1): x[m == e].tofile(D/f'm{e}.bin')
print('ordem', n, len(x))
