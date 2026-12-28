"""Busca completa de empates em (m,K,D1) entre grafos resistentes (nivel >= 3) de ordem n <= 13, a partir da ordem n-2.

Uso: python busca13.py n AVOS SAIDA TMP faixas [passadas]
AVOS: m{e}.bin com os grafos de ordem n-2 por numero de arestas. passadas: potencia de 2; sem ela, escolhe pelo disco livre.
Registro de 8 bytes: 37 bits de K | 27 bits do avo no lote; os outros 12 bits de K sao o balde. Portanto o K inteiro
(mod P) e comparado, e so os avos com algum K repetido sao gerados de novo. A segunda geracao precisa reencontrar
exatamente os registros repetidos, o que confere a gravacao, a leitura e o agrupamento.
"""
from nucleo13 import *
import json, time, hashlib, shutil
from pathlib import Path
NB, BL, MAXF = 4096, 512, 1 << 17
REG = int(os.environ.get('K13_REG', 16_000_000)); GRUPO = int(os.environ.get('K13_GRUPO', 16_000_000)); LOTE = REG*2//5
@njit(cache=True)
def filhos(x, q, m1, m, iV, sA, pA, sB, pB, a, a2, d, d2, c, w, e, G, G2, img, L, L2, o, W, Kb, Rb):
    """Todos os descendentes aceitos do avo x com m arestas. Devolve a quantidade; -1 se nao couber em Kb."""
    linhas(x, q, a); R = exigidos(a, q, 2)
    if R < 0: return 0
    ng = -1; dm = 0; z = 0
    for v in range(q): d[v] = pop(a[v]); dm = max(dm, d[v])
    for s1 in range(max(2, dm), q+1):
        s2 = m-m1-s1
        if s2 < s1 or s2 > q+1: continue
        n1, ng = aceita(a, q, 2, R, sA[pA[s1]:pA[s1+1]], s1, d, c, w, G, img, e, L, ng)
        for u in range(n1):
            S1 = L[u]; poe(a, q, S1, a2); R2 = exigidos(a2, q+1, 3)
            if R2 < 0: continue
            for v in range(q+1): d2[v] = pop(a2[v])
            n2, _ = aceita(a2, q+1, 3, R2, sB[pB[s2]:pB[s2+1]], s2, d2, c, w, G2, img, e, L2, -1)
            if not n2: continue
            if z+n2 > len(Kb): return -1
            kfilhos(a2, d2, q+1, m, L2, n2, iV, W, o)
            for v in range(n2): Kb[z] = o[v]; Rb[z] = (S1 << 12) | L2[v]; z += 1
    return z
@njit(cache=True)
def maior(p):
    r = 0
    for s in range(len(p)-1): r = max(r, p[s+1]-p[s])
    return r
@njit(parallel=True, cache=True)
def grava(xs, q, m1, m, sA, pA, sB, pB, npas, pas, cap, rec, bal, cont, tot):
    iV = inv(2*m); mA = maior(pA); mB = maior(pB)
    for b in prange((len(xs)+BL-1)//BL):
        a = np.zeros(q+2, np.int64); a2 = np.zeros(q+2, np.int64); d = np.zeros(q+2, np.int64); d2 = np.zeros(q+2, np.int64); c = np.zeros(q+3, np.int64); w = np.zeros(q+3, np.int64); e = np.zeros(q+3, np.int64); img = np.zeros(q+3, np.int64)
        G = np.zeros((48, q), np.int64); G2 = np.zeros((48, q+1), np.int64); L = np.empty(mA, np.int64); L2 = np.empty(mB, np.int64); o = np.empty(mB, np.int64); W = np.empty((2, mB, 2, q+1, q+2), np.int64); Kb = np.empty(MAXF, np.int64); Rb = np.empty(MAXF, np.int64)
        z = 0; t = 0
        for i in range(b*BL, min(len(xs), (b+1)*BL)):
            n = filhos(xs[i], q, m1, m, iV, sA, pA, sB, pB, a, a2, d, d2, c, w, e, G, G2, img, L, L2, o, W, Kb, Rb)
            if n < 0: t = -(1 << 60); break
            t += n
            for v in range(n):
                r = Kb[v] >> 12
                if (r & (npas-1)) != pas: continue
                if z < cap: rec[b*cap+z] = (r << 27) | i; bal[b*cap+z] = Kb[v] & 4095
                z += 1
        cont[b] = z; tot[b] = t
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
def junta(dados, ini, POS, v0, v1, base, cap, CK, CL, CA, cont):
    """Em cada balde devolve os registros de K repetido: K inteiro, lote e avo no lote."""
    nl = len(ini)
    for v in prange(v0, v1):
        N = 0
        for l in range(nl): N += POS[l, v+1]-POS[l, v]
        r = np.empty(N, np.int64); s = np.empty(N, np.int64); fim = np.empty(nl, np.int64); q = 0
        for l in range(nl):
            for i in range(ini[l]+POS[l, v], ini[l]+POS[l, v+1]): r[q] = dados[i] & 134217727; s[q] = (((dados[i] >> 27) & 137438953471) << 26) | q; q += 1
            fim[l] = q
        s.sort(); n = 0; w = base[v-v0]
        for i in range(N):
            h = s[i] >> 26
            if (i and s[i-1] >> 26 == h) or (i+1 < N and s[i+1] >> 26 == h):
                if n < cap[v-v0]: p = s[i] & 67108863; CK[w+n] = (h << 12) | v; CL[w+n] = np.searchsorted(fim, p, side='right'); CA[w+n] = r[p]
                n += 1
        cont[v-v0] = n
@njit(parallel=True, cache=True)
def acha(xs, q, m1, m, sA, pA, sB, pB, alvo, ini, K, X, R, cont):
    """Regenera os avos xs e guarda os descendentes com K em alvo (ordenado). ini: espaco reservado a cada avo."""
    iV = inv(2*m); mA = maior(pA); mB = maior(pB); B = 64
    for b in prange((len(xs)+B-1)//B):
        a = np.zeros(q+2, np.int64); a2 = np.zeros(q+2, np.int64); d = np.zeros(q+2, np.int64); d2 = np.zeros(q+2, np.int64); c = np.zeros(q+3, np.int64); w = np.zeros(q+3, np.int64); e = np.zeros(q+3, np.int64); img = np.zeros(q+3, np.int64)
        G = np.zeros((48, q), np.int64); G2 = np.zeros((48, q+1), np.int64); L = np.empty(mA, np.int64); L2 = np.empty(mB, np.int64); o = np.empty(mB, np.int64); W = np.empty((2, mB, 2, q+1, q+2), np.int64); Kb = np.empty(MAXF, np.int64); Rb = np.empty(MAXF, np.int64)
        for i in range(b*B, min(len(xs), (b+1)*B)):
            n = filhos(xs[i], q, m1, m, iV, sA, pA, sB, pB, a, a2, d, d2, c, w, e, G, G2, img, L, L2, o, W, Kb, Rb); z = 0
            for v in range(n):
                p = np.searchsorted(alvo, Kb[v])
                if p < len(alvo) and alvo[p] == Kb[v]:
                    if ini[i]+z < ini[i+1]: K[ini[i]+z] = Kb[v]; X[ini[i]+z] = xs[i]; R[ini[i]+z] = Rb[v]
                    z += 1
            cont[i] = z
def repete(h):
    o = np.argsort(h, kind='stable'); s = h[o]; e = s[1:] == s[:-1]
    return o[np.r_[False, e] | np.r_[e, False]] if len(h) else o
AQUI = Path(__file__).resolve().parent
def codigo():
    h = hashlib.sha256()
    for f in (AQUI/'busca13.py', AQUI/'nucleo13.py', AQUI.parent/'ordem12'/'nucleo12.py'): h.update(f.read_bytes().replace(b'\r\n', b'\n'))
    return h.hexdigest()[:16]
def faixa(n, m, avos, tmp, npas, pas):
    q = n-2; sA, pA = tabela(q); sB, pB = tabela(q+1); t0 = time.time(); arq = Path(tmp)/f's{n}_{m}_{pas}.bin'
    rec = np.empty(REG, np.int64); bal = np.empty(REG, np.int16); out = np.empty(REG, np.int64); LT = []; POS = []; ini = []; na = 0; ger = 0; mm = {}
    with open(arq, 'wb') as f:
        for m1 in range(q*(q-1)//2+1):
            p = Path(avos)/f'm{m1}.bin'
            if m-m1 < 4 or m-m1 > 2*q+1 or (m-m1)*q < 4*m1 or not p.exists() or not p.stat().st_size: continue
            mm[m1] = np.memmap(p, np.int64, 'r'); i = 0; mu = 8.0/npas; fol = 2.0; fim = len(mm[m1])
            while i < fim:
                nx = int(min(1 << 24, max(BL, LOTE/max(mu, .02)), fim-i)); cap = int(BL*mu*fol+2048)
                while -(-nx//BL)*cap > REG and nx > BL: nx = max(BL, nx//2)
                assert -(-nx//BL)*cap <= REG, 'aumente K13_REG'
                x = np.array(mm[m1][i:i+nx]); nb = -(-nx//BL); c = np.zeros(nb, np.int64); t = np.zeros(nb, np.int64)
                grava(x, q, m1, m, sA, pA, sB, pB, npas, pas, cap, rec, bal, c, t); assert t.min() >= 0, 'aumente MAXF'
                if c.max() > cap: fol = 1.1*(c.max()-2048)/(BL*mu)+.1; continue
                pos = np.empty(NB+1, np.int64); s = separa(rec, bal, c, cap, out, pos); out[:s].tofile(f)
                LT.append((m1, i)); POS.append(pos); ini.append(na); na += s; ger += int(t.sum()); i += nx; mu = max(.02, .5*mu+.5*s/nx, s/nx)
        f.flush(); os.fsync(f.fileno())
    del rec, bal, out; tg = time.time()-t0; assert arq.stat().st_size == 8*na
    r = dict(n=n, m=m, passada=pas, passadas=npas, gerados=ger, registros=na, lotes=len(LT), t_gera=round(tg, 1)); ek = dup = 0; emp = []
    if na:
        POS = np.array(POS); ini = np.array(ini); dados = np.memmap(arq, np.int64, 'r'); tam = np.diff(POS, axis=1).sum(0); assert tam.max() < 1 << 26, 'use mais passadas'
        lm = np.array([l[0] for l in LT]); li = np.array([l[1] for l in LT]); v = 0
        while v < NB:
            u = v+1
            while u < NB and tam[v:u+1].sum() < GRUPO: u += 1
            cap = tam[v:u]//20+500
            while True:
                base = np.r_[0, np.cumsum(cap)]; CK, CL, CA = (np.empty(base[-1], np.int64) for _ in range(3)); c = np.zeros(u-v, np.int64)
                junta(np.asarray(dados), ini, POS, v, u, base, cap, CK, CL, CA, c)
                if (c <= cap).all(): break
                cap = np.maximum(cap, c)
            sel = np.concatenate([np.arange(base[j], base[j]+c[j]) for j in range(u-v)]); CK, CL, CA = CK[sel], CL[sel], CA[sel]; v = u
            if not len(CK): continue
            alvo = np.unique(CK); M1 = lm[CL]; pos = li[CL]+CA; KK, XX, RR = [], [], []
            for m1 in np.unique(M1):
                w = M1 == m1; g, quantos = np.unique(pos[w], return_counts=True); a0 = np.r_[0, np.cumsum(quantos)]; K, X, R = (np.empty(a0[-1], np.int64) for _ in range(3)); ct = np.zeros(len(g), np.int64)
                acha(np.array(mm[int(m1)][g]), q, int(m1), m, sA, pA, sB, pB, alvo, a0, K, X, R, ct); assert np.array_equal(ct, quantos), 'regeneracao divergente'
                KK.append(K); XX.append(X); RR.append(R)
            K = np.concatenate(KK); X = np.concatenate(XX); R = np.concatenate(RR); assert np.array_equal(np.sort(K), np.sort(CK)), 'K divergente'
            ek += len(K); h = D1(X, R, q) ^ (K*0x2545F4914F6CDD1D); g = repete(h); X, R, h = X[g], R[g], h[g]
            if not len(h): continue
            y = novos(X, R, np.r_[0, np.nonzero(np.diff(h))[0]+1, len(h)], q) == 1; dup += int((~y).sum()); X, R, h = X[y], R[y], h[y]; g = repete(h)
            emp += [[int(h[i]), int(X[i]), int(R[i])] for i in g]
        del dados
    arq.unlink(); r.update(empates_K=ek, repetidos=dup, distintos=na-dup, empates_D1=emp, t_total=round(time.time()-t0, 1), codigo=codigo()); return r
# grafos esperados por faixa na ordem 13, por amostra de 0,03%; serve so para dividir o trabalho e o disco
EST = {42: 1e4, 44: 2.2e7, 45: 2.7e8, 46: 1.6e9, 47: 5e9, 48: 1.25e10, 49: 2.1e10, 50: 2.6e10, 51: 2.8e10, 52: 2.1e10, 53: 1.45e10, 54: 8.8e9, 55: 4.2e9, 56: 2.1e9, 57: 8.6e8, 58: 4e8, 60: 8e7, 65: 1e6, 78: 1}
def estima(m): return float(np.exp(np.interp(m, list(EST), np.log(list(EST.values())))))
def precisa(m, npas): return 8*1.2*estima(m)/npas+5e9
if __name__ == '__main__':
    n = int(sys.argv[1]); avos, saida, tmp = map(Path, sys.argv[2:5]); ms = eval(sys.argv[5]); fixo = int(sys.argv[6]) if len(sys.argv) > 6 else 0
    assert __debug__ and 5 <= n <= 13 and fixo & (fixo-1) == 0; saida.mkdir(parents=True, exist_ok=True); tmp.mkdir(parents=True, exist_ok=True)
    if n == 13: assert sum((avos/f'm{e}.bin').stat().st_size for e in range(56)) == 8*1018997864, 'catalogo de ordem 11 incompleto'
    for m in ms:
        ja = {int(f.stem.split('de')[1]) for f in saida.glob(f'm{m}_*de*.json')}; assert len(ja) <= 1, f'm={m}: divisoes misturadas {ja}'
        npas = ja.pop() if ja else fixo or 1
        if n == 13:
            while not ja and not fixo and not list(saida.glob(f'm{m}_*de*.json')) and npas < 64 and shutil.disk_usage(tmp).free < precisa(m, npas): npas *= 2
        for pas in range(npas):
            f = saida/f'm{m}_{pas}de{npas}.json'
            if f.exists(): r = json.loads(f.read_text()); assert r['codigo'] == codigo() and r['n'] == n, f'{f}: feito por outro codigo'; continue
            if n == 13 and shutil.disk_usage(tmp).free < precisa(m, npas): raise SystemExit(f'm={m}: preciso de {precisa(m, npas)/1e9:.0f} GB livres')
            r = faixa(n, m, avos, tmp, npas, pas); t = f.with_suffix('.tmp'); t.write_text(json.dumps(r)); t.replace(f)
            print(time.strftime('%d/%m %H:%M'), {k: v if k != 'empates_D1' else len(v) for k, v in r.items() if k not in ('codigo', 'n')}, flush=True)
