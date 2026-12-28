"""K da GPU contra kgeral (CPU) e diametro conferido na CPU, em filhos de avos sorteados. Uso: python testa_K.py n AVOS faixas avos_por_m1"""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cpu')); from nucleo13 import *; from gera_gpu import *
@njit(parallel=True, cache=True)
def ger(xs, rs, q, out, nv):
    for b in prange((len(xs)+255)//256):
        a = np.zeros(q+2, np.int64); a2 = np.zeros(q+2, np.int64); e = np.zeros(q+2, np.int64); M = np.zeros((2, q+2, q+3), np.int64)
        for i in range(b*256, min(len(xs), (b+1)*256)): neto(xs[i], rs[i] & 0xFFFFFF, q, a, a2, e); nv[i] = nivel(e, q+2); out[i] = kgeral(e, q+2, M)
n, av, ms, na = int(sys.argv[1]), Path(sys.argv[2]), eval(sys.argv[3]), int(sys.argv[4]); q = n-2; G = Gerador(q, NIVEL=1); tot = 0; por = {}
for m in ms:
    f = 0
    for m1 in range(q*(q-1)//2+1):
        p = av/f'm{m1}.bin'
        if not 1 <= m-m1 <= 2*q+1 or (m-m1)*q < 4*m1 or not p.exists() or not p.stat().st_size: continue
        mm = np.memmap(p, np.int64, 'r'); x = np.array(mm[np.sort(np.random.default_rng(97*m+m1).choice(len(mm), min(len(mm), na), replace=False))]); K, r = G.tudo(x, m1, m)
        if not len(K): continue
        if len(K) > 200000: s = np.random.default_rng(m1).choice(len(K), 200000, replace=False); K, r = K[s], r[s]
        r = r.astype(np.int64); g = np.empty(len(K), np.int64); nv = np.empty(len(K), np.int64); ger(x[r >> 24], r, q, g, nv); assert np.array_equal(g, K.astype(np.int64)) and nv.min() >= 1, (m, m1); f += len(K)
    tot += f; por[m] = f
print(f'PASS K ordem {n}: {tot} grafos com K identico ao da CPU e diametro <= 2', por)
