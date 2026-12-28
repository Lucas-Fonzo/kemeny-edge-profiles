"""Busca exaustiva de empates em (m,K,D1) entre grafos de diametro dois de ordem n, a partir do catalogo de ordem n-1.

Uso: python busca12.py n PAIS SAIDA TMP faixas [passadas] [fracao]
Cada faixa m vira um arquivo de registros de 8 bytes (29 bits de K | 23 bits do pai no lote | 11 bits de S), separado em
4096 baldes por outros 12 bits de K. Coincidencias de bits so acrescentam candidatos; K completo e recalculado depois.
"""
from nucleo12 import *
import sys, json, time, hashlib
from pathlib import Path
NB, BL, LOTE, REG = 4096, 1024, 12_000_000, 30_000_000
DIAM = not os.environ.get('K12_SEM_DIAMETRO')     # so para o controle positivo
@njit(parallel=True, cache=True)
def gera(xs, k, m, sz, sb, npas, pas, cap, rec, bal, cont, tot, dia):
    iV = inv(2*m); pb = 0
    while (1 << pb) < npas: pb += 1
    nbl = (len(xs)+BL-1)//BL
    for b in prange(nbl):
        a = np.zeros(k+1, np.int64); d = np.zeros(k+1, np.int64); c = np.zeros(k+1, np.int64); t = np.zeros(k+1, np.int64); e = np.zeros(k+1, np.int64)
        G = np.zeros((48, k), np.int64); img = np.zeros(k+1, np.int64); L = np.empty(len(sb), np.int64); o = np.empty(len(sb), np.int64)
        W = np.empty((2, len(sb), 2, k, k+1), np.int64); q = 0; w = b*cap; tt = 0
        for i in range(b*BL, min(len(xs), (b+1)*BL)):
            n = aceitos(xs[i], k, sb, sz, a, d, c, t, G, img, e, L, dia)
            if not n: continue
            tt += n; linhas(xs[i], k, a); kfilhos(a, d, k, m, L, n, iV, W, o)
            for z in range(n):
                r = o[z] >> 12
                if (r & (npas-1)) != pas: continue
                if q < cap:
                    rec[w+q] = (((r >> pb) & 536870911) << 34) | (i << 11) | L[z]; bal[w+q] = o[z] & 4095
                q += 1
        cont[b] = q; tot[b] = tt
@njit(parallel=True, cache=True)
def separa(rec, bal, cont, cap, out, pos):
    T = 32; nb = len(cont); H = np.zeros((T, NB), np.int64)
    for t in prange(T):
        for b in range(nb*t//T, nb*(t+1)//T):
            for i in range(b*cap, b*cap+cont[b]): H[t, bal[i]] += 1
    s = 0
    for v in range(NB):
        pos[v] = s
        for t in range(T): h = H[t, v]; H[t, v] = s; s += h
    pos[NB] = s
    for t in prange(T):
        for b in range(nb*t//T, nb*(t+1)//T):
            for i in range(b*cap, b*cap+cont[b]): v = bal[i]; out[H[t, v]] = rec[i]; H[t, v] += 1
    return s
@njit(parallel=True, cache=True)
def junta(dados, ini, POS, v0, v1, base, cap, C, Bt, cont):
    """Para cada balde: reune segmentos, ordena pela chave e devolve registros de chave repetida, com o lote."""
    nl = len(ini)
    for v in prange(v0, v1):
        N = 0
        for l in range(nl): N += POS[l, v+1]-POS[l, v]
        r = np.empty(N, np.int64); s = np.empty(N, np.int64); fim = np.empty(nl, np.int64); q = 0
        for l in range(nl):
            for i in range(ini[l]+POS[l, v], ini[l]+POS[l, v+1]): r[q] = dados[i]; s[q] = ((dados[i] >> 34) << 34) | q; q += 1
            fim[l] = q
        s.sort(); n = 0; w = base[v-v0]
        for i in range(N):
            h = s[i] >> 34
            if (i and s[i-1] >> 34 == h) or (i+1 < N and s[i+1] >> 34 == h):
                if n < cap[v-v0]:
                    p = s[i] & ((1 << 34)-1); C[w+n] = r[p] & ((1 << 34)-1); Bt[w+n] = np.searchsorted(fim, p, side='right')
                n += 1
        cont[v-v0] = n
def repete(h):
    o = np.argsort(h, kind='stable'); s = h[o]; e = s[1:] == s[:-1]
    return o[np.r_[False, e] | np.r_[e, False]] if len(h) else o
def codigo():
    h = hashlib.sha256()
    for f in ('nucleo12.py', 'busca12.py'): h.update(Path(__file__).with_name(f).read_bytes().replace(b'\r\n', b'\n'))
    return h.hexdigest()[:16]
def faixa(n, m, pais, tmp, npas, pas, frac=1.0, diz=print):
    k = n-1; SB = subconjuntos(k); t0 = time.time(); arq = Path(tmp)/f'r{m}_{pas}.bin'
    rec = np.empty(REG, np.int64); bal = np.empty(REG, np.int16); out = np.empty(REG, np.int64)
    LT = []; POS = []; ini = []; pos_arq = 0; gerados = 0; lidos = 0
    with open(arq, 'wb') as f:
        for sz in range(max(1, -(-2*m//n)), min(k, m)+1):       # grau maximo >= media
            p = Path(pais)/f'm{m-sz}.bin'
            if not p.exists() or not p.stat().st_size: continue
            mm = np.memmap(p, np.int64, 'r'); fim = len(mm) if frac == 1 else max(1, int(len(mm)*frac)); i = 0; mu = 40.0/npas; fol = 2.0
            if frac < 1: mm = mm[np.sort(np.random.default_rng(m*100+sz).choice(len(mm)//BL+1, max(1, int((len(mm)//BL+1)*frac)), replace=False))[:, None]*BL + np.arange(BL)[None, :]].ravel() if len(mm) > 50*BL else mm; fim = len(mm)
            while i < fim:
                np_ = int(min(1 << 23, max(BL, LOTE/max(mu, .01)), fim-i)); cap = int(min(BL*mu*fol+4096, BL*len(SB[sz])))
                while -(-np_//BL)*cap > REG: np_ = max(BL, np_//2)
                x = np.array(mm[i:i+np_]); nb = -(-np_//BL); c = np.zeros(nb, np.int64); t = np.zeros(nb, np.int64)
                gera(x, k, m, sz, SB[sz], npas, pas, cap, rec, bal, c, t, DIAM)
                if c.max() > cap: fol = 1.1*c.max()/(BL*mu)+.1; continue
                pos = np.empty(NB+1, np.int64); s = separa(rec, bal, c, cap, out, pos); out[:s].tofile(f)
                LT.append((sz, i)); POS.append(pos); ini.append(pos_arq); pos_arq += s; gerados += int(t.sum()); lidos += np_; i += np_
                mu = max(.02, .5*mu+.5*s/np_) if s/np_ < mu else s/np_
    del rec, bal, out; tg = time.time()-t0; res = dict(n=n, m=m, diametro_dois=DIAM, passada=pas, passadas=npas, pais=lidos, gerados=gerados, registros=pos_arq, lotes=len(LT), t_gera=round(tg, 1))
    emp = []; cand = ek = dup = 0
    if pos_arq:
        POS = np.array(POS); ini = np.array(ini); dados = np.memmap(arq, np.int64, 'r'); tam = np.diff(POS, axis=1).sum(0); v = 0
        lsz = np.array([l[0] for l in LT]); lin = np.array([l[1] for l in LT]); fz = {int(s): (np.memmap(Path(pais)/f'm{m-s}.bin', np.int64, 'r')) for s in set(lsz.tolist())}
        while v < NB:
            u = v+1
            while u < NB and u-v < 64 and tam[v:u+1].sum() < 16_000_000: u += 1
            cap = tam[v:u]//6+1000
            while True:
                base = np.r_[0, np.cumsum(cap)]; C = np.empty(base[-1], np.int64); Bt = np.empty(base[-1], np.int32); c = np.zeros(u-v, np.int64)
                junta(np.asarray(dados), ini, POS, v, u, base, cap, C, Bt, c)
                if (c <= cap).all(): break
                cap = np.maximum(cap, c)
            sel = np.concatenate([np.arange(base[j], base[j]+c[j]) for j in range(u-v)]); C = C[sel]; Bt = Bt[sel]; v = u
            if not len(C): continue
            S = C & 2047; loc = (C >> 11)+lin[Bt]; X = np.empty(len(C), np.int64); z = lsz[Bt]
            if frac == 1:
                for s in np.unique(z): w = np.nonzero(z == s)[0]; w = w[np.argsort(loc[w])]; X[w] = fz[int(s)][loc[w]]
            else: cand += len(C); continue
            K = Ks(X, S, k); assert K.min() >= 0; cand += len(C)
            g = repete(K); ek += len(g); X, S, K = X[g], S[g], K[g]
            if not len(X): continue
            h = D1(X, S, k) ^ (K*0x2545F4914F6CDD1D); g = repete(h)
            if not len(g): continue
            X, S, h = X[g], S[g], h[g]; g = np.r_[0, np.nonzero(np.diff(h))[0]+1, len(h)]
            q = novos(X, S, g, k); dup += int((q == 0).sum()); y = q == 1; X, S, h = X[y], S[y], h[y]; g = repete(h)
            emp += [[int(h[i]), int(X[i]), int(S[i])] for i in g]           # so nao isomorfos
        del dados
    arq.unlink(); res.update(candidatos=cand, empates_K=ek, repetidos=dup, distintos=pos_arq-dup, empates_D1=emp, t_total=round(time.time()-t0, 1), codigo=codigo())
    return res
if __name__ == '__main__':
    n = int(sys.argv[1]); pais, saida, tmp = map(Path, sys.argv[2:5]); ms = eval(sys.argv[5]); np0 = int(sys.argv[6]) if len(sys.argv) > 6 else 1; frac = float(sys.argv[7]) if len(sys.argv) > 7 else 1.0
    saida.mkdir(exist_ok=True, parents=True); tmp.mkdir(exist_ok=True, parents=True); assert __debug__ and n <= 12
    for m in ms:
        for pas in range(np0):
            f = saida/f'm{m}_{pas}de{np0}.json'
            if f.exists():
                r = json.loads(f.read_text()); assert r['codigo'] == codigo() and r['diametro_dois'] == DIAM and r['fracao'] == frac, f'{f}: feito por outro codigo ou modo'; continue
            r = faixa(n, m, pais, tmp, np0, pas, frac); r['fracao'] = frac; q = f.with_suffix('.tmp'); q.write_text(json.dumps(r)); q.replace(f)
            print({**r, 'empates_D1': len(r['empates_D1'])}, flush=True)
