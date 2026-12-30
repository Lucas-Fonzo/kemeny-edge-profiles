"""Empates em (m,K,D1) entre grafos de diametro <= 2 (NIVEL=1, padrao) ou resistentes (NIVEL=3) de ordem n<=13, a partir da ordem n-2, na GPU e sem disco temporario.
Uso: python busca_gpu.py n AVOS SAIDA faixas [passadas]        AVOS: TODOS os grafos de ordem n-2, conexos ou nao (entradas.py)
Cada passada cuida de uma fatia dos valores de K e varre todos os avos 2 a 4 vezes: 1 ou 2 filtros de bits e a coleta dos que
sobram. Toda varredura precisa repetir a contagem e a soma de verificacao da primeira. Retoma por passada (um json cada)."""
import json, sys, time, math
from gera_gpu import *
NIVEL = int(os.environ.get('NIVEL', 0))
FMIN = int(os.environ.get('FMIN', 10**9))                            # a partir de tantas passadas, a fatia sai de K mod 2^26-5 e so ela ganha o K completo
XF = float(os.environ.get('XF', .158))                           # grafos por bit de VRAM em cada passada; o limite com EK e 0,162
EK = float(os.environ.get('EK', .02))                                                        # empates reais em K esperados (medido no modo correto: ~0,13% em n=13, m=55)
def fatia(b, ini, n, t): r = object.__new__(Buf); r.n, r.t, r.p = int(n), np.dtype(t), U64(b.p.value+int(ini)); assert ini % 8 == 0 and ini+r.n*r.t.itemsize <= b.n; return r
def codigo(): return hashlib.sha256(b''.join((AQUI/f).read_bytes().replace(b'\r\n', b'\n') for f in ('busca_gpu.py', 'gera_gpu.py', 'gpu.py', 'nucleo.cu'))).hexdigest()[:16]
class Motor:
    def __init__(s, n, avos, lote=int(os.environ.get('LOTE', 1 << 17)), vram=None, frac=1.0):
        s.n, s.q, s.avos, s.frac = n, n-2, Path(avos), frac; s.compat = False; s.G = Gerador(s.q, lote=lote, cpai=int(os.environ.get('CPAI', 4_000_000)), cch=int(os.environ.get('CCH', 24_000_000)), NIVEL=NIVEL); g = s.G.g
        s.M = int(min(vram or 1e18, g.livre()-float(os.environ.get('FOLGA', 4e8))))//4096*4096; s.ar = g.aloca(s.M, np.uint8); s.tot = g.aloca(3, np.uint64); s.tsel = g.aloca(2, np.uint64); s.fat = None; s.cnt = g.aloca(4, np.uint32); s.cap = s.M//4//12//2*2; s.mod = s.G.mod
    def lotes(s, m, frac=None):
        fr = frac or s.frac
        for e in range(s.q*(s.q-1)//2+1):
            p = s.avos/f'm{e}.bin'
            if m-e < 2*NIVEL-1 or m-e > 2*s.q+1 or (m-e)*s.q < 4*e or not p.exists() or not p.stat().st_size: continue
            mm = np.memmap(p, np.uint64, 'r')
            if fr < 1: nb = -(-len(mm)//256); b = np.sort(np.random.default_rng(1000*m+e).choice(nb, max(1, round(nb*fr)), replace=False)); it = (np.concatenate([mm[j*256:(j+1)*256] for j in b[i:i+s.G.lote//256]]) for i in range(0, len(b), s.G.lote//256))
            else: it = (np.array(mm[i:i+s.G.lote]) for i in range(0, len(mm), s.G.lote))
            for x in it: yield e, x
    def varre(s, m, f, frac=None, fat=None):
        """Gera a faixa inteira e aplica f(familias) a cada lote; devolve (filhos, soma de verificacao, passaram)."""
        s.tot.zera(); s.nv += 1; fat = fat and fat[0] >= FMIN and fat; s.tsel.zera()
        for e, x in s.lotes(m, frac):
            for c in s.G.roda(x, e, m, fat=fat and (*fat, s.tsel)): f(c[1], c[2], *((1, 0) if fat else s.fat or (1, 1)))
        s.G.g.sinc(); s.G.confere(); r = [int(v) for v in s.tot.le()]; return [int(v) for v in s.tsel.le(2)]+r[2:] if fat else r
    def estima(s, m):
        T = sum(len(np.memmap(p, np.uint64, 'r')) for e in range(56) if 2*NIVEL-1 <= m-e <= 2*s.q+1 and (m-e)*s.q >= 4*e and (p := s.avos/f'm{e}.bin').exists() and p.stat().st_size); fr = min(1, (3e6 if NIVEL > 1 else 1e5)/max(1, T*s.frac))*s.frac
        s.fat = None; r = s.varre(m, lambda nf, nc, a, b: s.mod('k_filtro', th(nc), s.G.K, th(nc), nc, a, b, 0, s.ar, 1, s.ar, s.ar, 1, s.tot), fr); return r[0]/fr*s.frac     # fatia 1 de 1 nao existe: so conta
    def grupos(s, h, ns, hh, ix, H, par):
        """Agrupa h[:ns]; devolve (pares, elementos em grupos)."""
        nb = ns//16+1; s.mod('k_conta', ns, h, ns, nb, fz(H, nb)); c = np.cumsum(H.le(nb), dtype=np.uint64); assert int(c[-1]) == ns; c = c.astype(np.uint32); H.poe(np.r_[np.uint32(0), c[:-1]]); s.mod('k_espalha', ns, h, ns, nb, H, hh, ix)
        s.cnt.zera(); s.mod('k_grupo', nb, H, nb, hh, ix, par if par else 0, par.n if par else 0, s.cnt); r = s.cnt.le(2); assert not par or r[0] <= par.n, 'fila de pares cheia'; return int(r[0]), int(r[1])
    def passada(s, m, npas, pas, ger=None):
        """Uma fatia de K. Memoria: [0,1/2) B1 | [1/2,3/4) B2 | [3/4,1) guardados; antes disso A1 em [1/2,1) e A2 em [3/4,1)."""
        G, M, t0 = s.G, s.M, time.time(); s.nv = 0; fat = s.fat = (npas, pas); C1 = M//2*8; C2 = M//4*8; B1 = fatia(s.ar, 0, M//8, np.uint32); A1 = fatia(s.ar, M//2, M//8, np.uint32); B2 = fatia(s.ar, M//2, M//16, np.uint32); A2 = fatia(s.ar, M//4*3, M//16, np.uint32)
        B1.zera(); A1.zera(); r = s.varre(m, lambda nf, nc, a, b: s.mod('k_filtro', th(nc), G.K, th(nc), nc, a, b, 0, B1, C1, A1, B1, C1, s.tot), fat=fat); conf = r[:2]; reg = r[2]; nfil = 1; l = reg/C1; esp = reg*(sobra(l, 2)+EK)
        if esp > .8*s.cap: B2.zera(); A2.zera(); r = s.varre(m, lambda nf, nc, a, b: s.mod('k_filtro', th(nc), G.K, th(nc), nc, a, b, 1, B1, C1, A2, B2, C2, s.tot), fat=fat); assert r[:2] == conf, 'varredura divergente'; nfil = 2; l = r[2]/C2; esp = r[2]*sobra(l, 3)+EK*reg
        if esp > .95*s.cap: return s.divide(m, npas, pas)
        ox = fatia(s.ar, M//4*3, s.cap, np.uint64); os_ = fatia(s.ar, M//4*3+8*s.cap, s.cap, np.uint32); tf = time.time()-t0; fz(s.cnt, 4); res = dict(empates_K=0, repetidos=0); emp = []
        r = s.varre(m, lambda nf, nc, a, b: (s.mod('k_peneira', th(nc), G.K, th(nc), nc, a, b, nfil, B1, C1, B2, C2, s.tot), s.mod('k_guarda', nf, G.xs, G.pj, G.F, G.C, G.K, nf, ox, os_, s.cap, s.cnt)), fat=fat); assert r[:2] == conf, 'varredura divergente'; ns = r[2]
        if ns > s.cap: return s.divide(m, npas, pas)                                                  # nao coube
        assert ns == int(s.cnt.le(1)[0]); te = time.time(); s.fecha(m, ns, ox, os_, res, emp); te = time.time()-te; res['guardados'] = ns
        return dict(n=s.n, m=m, passada=pas, passadas=npas, gerados=conf[0], soma=conf[1], registros=reg, varreduras=s.nv, **res, distintos=reg-res['repetidos'], empates_D1=emp, t_filtros=round(tf, 1), t_empates=round(te, 1), t_total=round(time.time()-t0, 1), compat=s.compat, nivel=NIVEL, vram=s.M, gpu=s.G.g.nome, codigo=codigo())
    def divide(s, m, npas, pas):
        """Metades exatas da fatia pas de npas: fatias 2pas e 2pas+1 de 2npas."""
        a, b = (s.passada(m, 2*npas, 2*pas+i) for i in (0, 1)); assert (a['gerados'], a['soma']) == (b['gerados'], b['soma'])
        for k in ('registros', 'varreduras', 'guardados', 'empates_K', 'repetidos', 'distintos', 't_filtros', 't_empates', 't_total', 'empates_D1'): a[k] = a[k]+b[k]
        return {**a, 'passada': pas, 'passadas': npas}
    def fecha(s, m, ns, ox, os_, res, emp):
        """D1, grupos (K,D1) e isomorfismo dos guardados. Reusa a memoria dos filtros."""
        if not ns: return
        M = s.M; lim = 3*M//4
        h = fatia(s.ar, 0, ns, np.int64); ok = fatia(s.ar, 8*ns, ns, np.int64); a = 16*ns; hh = fatia(s.ar, a, ns, np.uint64); a += 8*ns; H = fatia(s.ar, a, ns//16+2, np.uint32); a += (4*H.n+7)//8*8; ix = fatia(s.ar, a, ns, np.uint32); a += (4*ns+7)//8*8; par = fatia(s.ar, a, (lim-a)//8, np.uint64)
        s.cnt.zera(); passo = 1 << 22
        for i in range(0, ns, passo): k = min(passo, ns-i); s.mod('k_D1', k, des(ox, i), des(os_, i), des(ok, i), k, pow(2*m, -1, P), pow(2*m-2, -1, P), des(h, i), s.cnt)
        c = s.cnt.le(2); assert not c[0], f'K divergente: {c}'; res['pontes'] = res.get('pontes', 0)+int(c[1])
        res['empates_K'] += s.grupos(ok, ns, hh, ix, H, None)[1]
        np_, _ = s.grupos(h, ns, hh, ix, H, par); s.cnt.zera(); ruim = s.G.fe
        for i in range(0, np_, passo): k = min(passo, np_-i); s.mod('k_iso', k, ox, os_, des(par, i), k, ruim, ruim.n, s.cnt)
        nr = int(s.cnt.le(1)[0]); assert nr <= ruim.n; res['repetidos'] += np_-nr
        if nr: s.cpu(ruim.le(nr), h, ox, os_, ns, res, emp)
    def cpu(s, ruim, h, ox, os_, ns, res, emp):
        """Grupos com algum par nao isomorfo ao primeiro: decide na CPU com o codigo original."""
        sys.path.insert(0, str(AQUI/'cpu')); from nucleo13 import novos, D1; hv = h.le(); alvo = np.unique(hv[(ruim >> np.uint64(32)).astype(np.int64)]); g = np.nonzero(np.isin(hv, alvo))[0]; g = g[np.argsort(hv[g], kind='stable')]
        hv = hv[g]; X = em(ox, g).astype(np.int64); R = em(os_, g).astype(np.int64) & 0x7FFFFF; y = novos(X, R, np.r_[0, np.nonzero(np.diff(hv))[0]+1, len(hv)], s.q) == 1
        res['repetidos'] += int((~y).sum())-(len(g)-len(alvo)-len(ruim))                                # os isomorfos ao primeiro ja foram contados
        X, R, hv = X[y], R[y], hv[y]; _, j, c = np.unique(hv, return_inverse=True, return_counts=True); z = c[j] > 1; emp += [[int(a), int(b), int(c_)] for a, b, c_ in zip(hv[z], X[z], R[z])]
def em(b, g, k=1 << 22): return np.concatenate([b.le(min(k, b.n-i), i)[g[(g >= i) & (g < i+k)]-i] for i in range(0, int(g.max())+1, k)]) if (np.diff(g) >= 0).all() else em(b, np.sort(g), k)[np.argsort(np.argsort(g, kind='stable'), kind='stable')]      # b[g], lendo em blocos
def sobra(l, k): return (1-math.exp(-k*l))**k                       # falsos positivos com l grafos por celula e k posicoes por grafo
def th(nc): return min(nc, max(1 << 16, nc//32))
def fz(b, n): ck(cu.cuMemsetD8_v2(b.p, C.c_ubyte(0), C.c_size_t(n*b.t.itemsize))); return b
if __name__ == '__main__':
    n = int(sys.argv[1]); saida = Path(sys.argv[3]); fixo = int(sys.argv[5]) if len(sys.argv) > 5 else 0; assert __debug__ and 5 <= n <= 13; saida.mkdir(parents=True, exist_ok=True); s = Motor(n, sys.argv[2], vram=float(os.environ.get('VRAM', 0)) or None)
    for m in eval(sys.argv[4]):
        ja = {int(f.stem.split('de')[1]) for f in saida.glob(f'm{m}_*de*.json')}; assert len(ja) <= 1; s.nv = 0
        npas = ja.pop() if ja else fixo or max(1, math.ceil(s.estima(m)*1.1/(XF*s.M*8)))                  # acima disso a passada se divide sozinha
        for pas in range(npas):
            f = saida/f'm{m}_{pas}de{npas}.json'
            if f.exists(): assert json.loads(f.read_text())['codigo'] == codigo(), f'{f}: feito por outro codigo'; continue
            r = s.passada(m, npas, pas); t = f.with_suffix('.tmp'); t.write_text(json.dumps(r)); t.replace(f); print(time.strftime('%H:%M:%S'), {k: v if k != 'empates_D1' else len(v) for k, v in r.items() if k not in ('codigo', 'n', 'soma', 'vram', 'gpu', 'compat')}, flush=True)
