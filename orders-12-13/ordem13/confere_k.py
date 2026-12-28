"""Conjunto de valores de K da faixa pelo programa de dois passos, contra o arquivo do caminho de um passo."""
import proto13 as p, numpy as np, sys
from nucleo13 import *
from pathlib import Path
av, m, d = Path(sys.argv[1]), int(sys.argv[2]), sys.argv[3]; q = 10; sA, pA = tabela(q); sB, pB = tabela(q+1); KK = []
for m1 in range(46):
    x = np.fromfile(av/f'm{m1}.bin', np.int64)
    if not len(x) or m-m1 < 4 or m-m1 > 21: continue
    for i in range(0, len(x), 1 << 19):
        y = x[i:i+(1 << 19)]; nb = -(-len(y)//512); cap = 4096
        while True:
            K = np.empty(nb*cap, np.int64); R = np.empty(nb*cap, np.int64); c = np.zeros(nb, np.int64); me = np.zeros(nb, np.int64); gera(y, 0, q, m1, m, sA, pA, sB, pB, 512, cap, K, R, c, me)
            if c.max() <= cap: break
            cap = int(c.max())
        KK.append(K[(np.arange(cap)[None, :] < c[:, None]).ravel()])
K = np.unique(np.concatenate(KK)); L = np.load(f'{d}/k{m}.npy'); print(m, 'conjuntos de K iguais:', np.array_equal(K, L), len(K)); assert np.array_equal(K, L)
