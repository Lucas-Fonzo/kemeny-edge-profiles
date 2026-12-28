"""Confere o gerador de dois passos: mesmos K (sem repetidos) por outro caminho, do catalogo de ordem 11 em um passo.
Os dois lados devem produzir exatamente o mesmo conjunto de valores de K."""
from nucleo13 import *
import json
from pathlib import Path
@njit(parallel=True, cache=True)
def um(xs, k, m, sz, sb, BL, cap, K, S_, cont):
    iV = inv(2*m)
    for b in prange((len(xs)+BL-1)//BL):
        a = np.zeros(k+1, np.int64); d = np.zeros(k+1, np.int64); c = np.zeros(k+2, np.int64); w = np.zeros(k+2, np.int64); e = np.zeros(k+2, np.int64); G = np.zeros((48, k), np.int64); img = np.zeros(k+2, np.int64); L = np.empty(len(sb), np.int64); o = np.empty(len(sb), np.int64); W = np.empty((2, len(sb), 2, k, k+1), np.int64); z = 0
        for i in range(b*BL, min(len(xs), (b+1)*BL)):
            linhas(xs[i], k, a); R = exigidos(a, k, 3)
            if R < 0: continue
            for v in range(k): d[v] = pop(a[v])
            n, _ = aceita(a, k, 3, R, sb, sz, d, c, w, G, img, e, L, -1)
            if not n: continue
            kfilhos(a, d, k, m, L, n, iV, W, o)
            for v in range(n):
                if z < cap: K[b*cap+z] = o[v]
                z += 1
        cont[b] = z
av = Path(sys.argv[1]); sb, pb = tabela(11)
for m in eval(sys.argv[2]):
    KK = []
    for sz in range(4, 12):
        f = av/f'm{m-sz}.bin'
        if m-sz > 55 or not f.stat().st_size or sz < 2*m/12: continue
        mm = np.memmap(f, np.int64, 'r')
        for i in range(0, len(mm), 1 << 21):
            x = np.asarray(mm[i:i+(1 << 21)]); nb = -(-len(x)//512); cap = 2048
            while True:
                K = np.empty(nb*cap, np.int64); s_ = np.empty(nb*cap, np.int64); c = np.zeros(nb, np.int64); um(x, 11, m, sz, sb[pb[sz]:pb[sz+1]], 512, cap, K, s_, c)
                if c.max() <= cap: break
                cap = int(c.max())
            KK.append(K[(np.arange(cap)[None, :] < c[:, None]).ravel()])
    K = np.unique(np.concatenate(KK)); r = json.loads(Path(f'resist12/m{m}.json').read_text())
    print(m, 'um passo: gerados', sum(map(len, KK)), 'valores de K', len(K), '| dois passos: gerados', r['gerados'], 'distintos', r['distintos'], flush=True)
    np.save(Path(sys.argv[3])/f'k{m}.npy', K)
