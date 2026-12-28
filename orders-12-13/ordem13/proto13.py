"""Uso: python proto13.py n AVOS SAIDA faixas [fracao]   (AVOS: m{e}.bin com os grafos de ordem n-2)
Uma faixa de arestas por vez, em memoria. Com fracao<1 mede uma amostra de blocos de avos."""
from nucleo13 import *
import json, time
from pathlib import Path
BL = 512
def repete(h):
    o = np.argsort(h, kind='stable'); s = h[o]; e = s[1:] == s[:-1]
    return o[np.r_[False, e] | np.r_[e, False]] if len(h) else o
def faixa(n, m, avos, frac=1.0):
    q = n-2; sA, pA = tabela(q); sB, pB = tabela(q+1); t0 = time.time(); NBK = 8; KK = [[] for _ in range(NBK)]; RR = [[] for _ in range(NBK)]; ger = 0; meio = 0; lidos = 0; desl = {}; pos = 0; dens = 1.0
    for m1 in range(q*(q-1)//2+1):
        f = Path(avos)/f'm{m1}.bin'
        if not f.exists() or not f.stat().st_size: continue
        mm = np.memmap(f, np.int64, 'r'); desl[m1] = (pos, len(mm)); pos0 = pos; pos += len(mm)
        if m-m1 < 4 or m-m1 > 2*q+1 or m-m1 < 2*(2*m1/q): continue       # dois vertices de grau >= media
        ch = 1 << 20; ini = list(range(0, len(mm), ch))
        if frac < 1:
            nb = -(-len(mm)//BL); esc = np.sort(np.random.default_rng(1000*m+m1).choice(nb, max(1, round(nb*frac)), replace=False)); ini = [esc[i:i+2048] for i in range(0, len(esc), 2048)]
        for i in ini:
            if frac < 1: x = np.concatenate([np.asarray(mm[j*BL:(j+1)*BL]) for j in i]); i = 0
            else: x = np.asarray(mm[i:i+ch])
            nb = -(-len(x)//BL)
            while True:
                cap = int(256+BL*dens*2); K = np.empty(nb*cap, np.int64); R = np.empty(nb*cap, np.int64); c = np.zeros(nb, np.int64); me = np.zeros(nb, np.int64)
                gera(x, pos0+i, q, m1, m, sA, pA, sB, pB, BL, cap, K, R, c, me)
                if c.max() <= cap: break
                dens = c.max()/BL
            s = (np.arange(nb*cap).reshape(nb, cap) < (np.arange(nb)*cap+c)[:, None]).ravel(); K = K[s]; R = R[s]; ger += len(K); meio += int(me.sum()); lidos += len(x)
            if frac == 1:
                v = K & (NBK-1)
                for j in range(NBK): t = v == j; KK[j].append(K[t]); RR[j].append(R[t])
    tg = time.time()-t0; r = dict(n=n, m=m, fracao=frac, avos=lidos, pais=meio, gerados=ger, t_gera=round(tg, 2))
    if frac < 1: return r
    ek = dup = 0; emp = []
    for j in range(NBK):                                    # K iguais caem sempre no mesmo grupo
        if not KK[j]: continue
        K = np.concatenate(KK[j]); KK[j] = None; R = np.concatenate(RR[j]); RR[j] = None; g = repete(K); K, R = K[g], R[g]; ek += len(K)
        if not len(K): continue
        X = np.empty(len(K), np.int64); ix = R >> 23
        for m1, (p, l) in desl.items():
            w = (ix >= p) & (ix < p+l)
            if w.any(): X[w] = np.memmap(Path(avos)/f'm{m1}.bin', np.int64, 'r')[ix[w]-p]
        h = D1(X, R, q) ^ (K*0x2545F4914F6CDD1D); g = repete(h); X, R, h = X[g], R[g], h[g]
        if len(h):
            y = novos(X, R, np.r_[0, np.nonzero(np.diff(h))[0]+1, len(h)], q) == 1; dup += int((~y).sum()); X, R, h = X[y], R[y], h[y]; g = repete(h); emp += [[int(h[i]), int(X[i]), int(R[i] & 8388607)] for i in g]
    r.update(empates_K=ek, repetidos=dup, distintos=ger-dup, empates_D1=emp, t_total=round(time.time()-t0, 2)); return r
if __name__ == '__main__':
    n = int(sys.argv[1]); out = Path(sys.argv[3]); out.mkdir(parents=True, exist_ok=True); fr = float(sys.argv[5]) if len(sys.argv) > 5 else 1.0; assert __debug__ and n <= 13
    for m in eval(sys.argv[4]):
        f = out/f'm{m}.json'
        if f.exists(): continue
        r = faixa(n, m, sys.argv[2], fr); f.write_text(json.dumps(r)); print({**r, 'empates_D1': len(r.get('empates_D1', []))}, flush=True)
