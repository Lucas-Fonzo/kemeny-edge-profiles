"""Empates em (m,K,D1) entre grafos de diametro <= 2 de ordem n<=13, a partir de TODOS os grafos de ordem n-2, na GPU e sem disco temporario.
Uso: python motor4.py n AVOS SAIDA faixas [passadas]
A fatia de cada passada e um intervalo do valor real de K, com folga para o arredondamento. Cada passada tem 3 etapas: 1o par de filtros (em 1 ou 2 partes da fatia, com o segundo filtro em comum), 2o par e coleta. A contagem e a soma das chaves tem de se repetir em todas as etapas. Retoma por passada (um json cada).
Motor: tabelas, filtros e fechamento. Operario: filas proprias e um lote de avos por vez; varios trabalham em paralelo para a placa nao esperar o Python."""
import json, sys, time, math, itertools
from concurrent.futures import ThreadPoolExecutor
from gpu import *
P = 2**49-81; PRI = (4093, 4091, 4079, 4073); B1, B2 = .1, .15; E = os.environ.get; XF = (.18, .29); EK = .0025; DK = (4e-5, 6e-5); KMAX = 40.; MAX = int(E('MAXF', 1 << 13))
POSTOS = {0: range(0, 13), 2: range(2, 13), 3: range(3, 13), 4: range(4, 13), 5: range(5, 13), 6: range(6, 13)}      # modulos de fatia; 0 traz os postos 0 e 1
CH, NCH, LOGS = 4096, 4096, 64      # pais por bloco e blocos por classe, como no nucleo; despejos por leitura de contagens
def _reg(v): return ('-prec-div=false',)+((f'-maxrregcount={v}',) if int(v) else ())
OPAIS, OBASE, OCH = _reg(E('RPAIS', 88)), _reg(E('RBASE', 0)), _reg(E('RCH', 128)); OFAT = {p: _reg(E('RFAT', r)) for p, r in {0: 112, 2: 160, 3: 160, 4: 0, 5: 0, 6: 0}.items()}      # registradores por thread, medidos
REGRA = E('REGRA', 'auto'); LIMI = (.53, .70)      # regra do grau minimo entre estas fracoes de arestas; medido na ordem 13
ALVO = float(E('ALVO', .9))      # quanto da fila encher, pela previsao
class Pk(C.Structure): _fields_ = [('p', C.c_float*4), ('ip', C.c_float*4), ('c', C.c_float*4)]
class Pf(C.Structure): _fields_ = [(k, C.c_float) for k in ('c', 'C', 'H', 'M2')]
ANTIGO = ('325337b73f40253c', 'f0a1844bdea6a897', 'fbde4e923eaec4eb')      # mesma conta com folga (1e-5, 3e-5) e (4e-5, 6e-5) fixas: as passadas prontas valem (as da primeira foram recontadas)
folga = lambda mi, lo, hi: max(DK[mi], min(1e-3, .01*(hi-lo)))      # fatia larga: centro longe do corte, erro maior; e a folga ali quase nao custa
class Fi(C.Structure): _fields_ = [(k, C.c_uint64) for k in ('A', 'B1', 'B2', 'WA', 'W1', 'W2', 'nf')]
FONTES = ('motor4.py', 'gpu.py', 'nucleo4.cu')
def fonte(base):
    """Texto do nucleo; pais e fatias usam so a parte de cima, entao mexer no resto nao os recompila."""
    s = (AQUI/'nucleo4.cu').read_text(encoding='utf8'); return s if base else s[:s.index('#if !defined(POSTO)&&!defined(PAIS)')]
def codigo(): return hashlib.sha256(b''.join((AQUI/f).read_bytes().replace(b'\r\n', b'\n') for f in FONTES)).hexdigest()[:16]
def des(b, i, t=None): r = object.__new__(Buf); r.t = t or b.t; r.p = U64(b.p.value+int(i)*b.t.itemsize); r.n = int((b.n-i)*b.t.itemsize//r.t.itemsize); return r
def cp(d, o, n): ck(cu.cuMemcpyDtoDAsync_v2(d.p, o.p, C.c_size_t(int(n)*o.t.itemsize), fila()), 'DtoD')
def cen(x, p): x %= p; return x if x <= p//2 else x-p
def f32(x): return float(np.float32(x))
def desce(R, NL):
    """Combinacoes de R entre NL livres na ordem da arvore comum (folhas4)."""
    if R == 0: return [0]
    if R == 1: return [1 << w for w in range(NL)]
    if R == 2: return [1 << w | 1 << v for w in range(1, NL) for v in range(w)]
    return [1 << u | x for u in range(NL-1, R-2, -1) for x in desce(R-1, u)]
def ordem(R, NL):
    """Ordem em que o nucleo visita as combinacoes de R entre NL livres (0 = lugar vazio)."""
    if (R, NL) not in ((4, 11), (4, 12), (5, 12)): return desce(R, NL)
    if R == 5: F = [(a, b, p, v, w) for a in range(3) for b in range(a+1, 4) for p in [*range(b+1, 4), 4, 5, 6] for v in range(p+1, 11 if p < 4 else 8) for w in range(max(v+1, 4 if p < 4 else 8), 12)]      # 264 folhas em 9 palavras; ver trio_
    else: F = [(a, b, v, w) for a in range(3) for b in range(a+1, 4) for v in range(b+1, 8) if v > 3 or (a+b < 4 and b < 3) for w in range(v+1, 12)]      # tres giros de 165 folhas em 6 palavras de 32 bits; ver primeiro_ e par_
    return [x if x < 1 << NL else 0 for g in range(3) for x in [sum(1 << (i+4*g) % 12 for i in f) for f in F]+[0]*(-len(F) % 32)]
class Operario:
    """Contagens na placa (o.cnt): 0 fatia | 1 barato | 2 pivo nulo | 3 grau alto | 4 pivo nulo de novo | 5 filtro | 6 empates | 7 simetrias | 8 e 9 os que seguem para o teste lento | 10 folhas abertas | 11 primeira classe que nao coube. o.cc: selecionados por classe."""
    def __init__(o, s, lote, cF, cpai):
        a = s.g.aloca; u8, u4 = np.uint64, np.uint32; o.s, o.lote, o.cF, o.nch = s, lote, cF, min(NCH, cpai//CH); nx = max(lote, 1 << 18); o.xs, o.xr, o.ln = a(lote, u8), a(nx, u8), a(16*nx, np.uint16); o.nx = nx; o.pais, o.V, o.H = a(o.nch*CH, u8), a(256*NCH, u4), a(259, u4)
        o.F0, o.F1, o.ch, o.F2, o.c2 = (a(cF, u8) for _ in range(5)); o.L0, o.L1, o.L2 = (a(cF, u4) for _ in range(3)); o.cnt, o.log, o.tot, o.mau = a(272, u4).zera(), a(272*LOGS, u4), a(6, u8).zera(), a(4, u4).zera(); o.cc = des(o.cnt, 16); o.nfl = o.refeitas = o.nsel = o.uso = o.nc = 0
    def L(o, nome, n, *args, mod=None, bloco=256): return Lanc(mod or o.s.mod, nome, n, *args, bloco=bloco)
    def vai(o, *ls):
        q = fila()
        for l in ls:
            l(q)
            if o.s.perfil: o.s.g.sinc()
    def _r(o, nome, n, *args, mod=None, **k): (mod or o.s.mod)(nome, n, *args, **k)
    def monta(o, fim):
        """Lancamentos da varredura atual (fatia, etapa e destino fixos), prontos para repetir em todo despejo. fim(operario, F, ch, pn) devolve os ultimos; None: para na fatia."""
        s = o.s; L, c, t, cF = o.L, lambda i: des(o.cnt, i), s.g.sms*512, o.cF; o.lp = L('k_pais', s.warps*32, o.xs, o.xr, o.ln, 0, 0, s.cb, s.ci, o.pais, o.H, o.V, o.nch, mod=s.mg, bloco=128); o.ld = L('k_desempata', s.warps*32, o.ln, 0, o.pais, o.H, o.V, o.nch, mod=s.mg, bloco=128)
        o.lf = {(r, nl): L(f'k_f{r}_{nl}', 1, o.ln, o.pais, des(o.V, (r*16+nl)*NCH), 0, s.pm, des(s.tod, d), 0, s.f, o.F0, o.cnt, cF, des(o.cc, r*16+nl), mod=s.mp[p], bloco=128) for (r, nl), (p, d) in s.od.items()}
        o.la = lambda r, nl, i, k, e: L('k_abre', k, o.pais, des(o.V, (r*16+nl)*NCH), i, k, s.m-e, o.F2, c(10), cF); o.le_ = L('k_dentro', t, o.ln, o.F2, t, c(10), cF, s.f, o.F0, o.cnt, des(o.cc, 255)); o.lc = []; o.lk = L('k_corta', 1, o.cnt, o.cc, cF, bloco=32)
        if fim is None: return
        o.lc = [L('k_barato', t, o.ln, o.F0, t, c(0), cF, o.F1, c(1))]+o.l_chaves(s.real); F, ch, pn = o.F1, o.ch, c(1)
        if s.nf: o.lc.append(L('k_passa', MAX, F, ch, MAX, pn, cF, s.fi, o.F2, o.c2, c(5))); F, ch, pn = o.F2, o.c2, c(5)
        o.lc += [L('k_canon', t, o.ln, o.xr, F, ch, t, pn, cF, o.L0, o.L1, c(6)), L('k_empate', t, o.ln, F, ch, o.L0, t, c(6), cF, o.L2, c(8)), L('k_lento', t, o.ln, F, ch, o.L2, t, c(8), cF), L('k_gemeos', t, o.ln, o.xr, F, ch, o.L1, t, c(7), cF, o.L2, c(9)), L('k_autom', t, o.ln, o.xr, F, ch, o.L2, t, c(9), cF)]+fim(o, F, ch, pn)
    def l_chaves(o, real):
        """Chave de F1[:cnt[1]] em o.ch (adjacencia em o.ln). Pivo nulo: outra tentativa e, por fim, o calculo exato. real: marca quem e proprio da fatia."""
        s = o.s; c = lambda i: des(o.cnt, i); t, cF = s.g.sms*512, o.cF; a = (s.inv, s.z, s.f, C.c_float(s.lo), C.c_float(s.hi), real, o.ch, o.L0, o.L1, c(2), o.tot, o.mau); o.lx = L_ = o.L('k_exato', 1024, o.ln, o.F1, 0, 1024, c(1), cF, s.m, s.pr, o.ch, o.mau, o.tot, 1024)      # confere uma amostra
        r = [o.L('k_chaveG', t, o.ln, o.F1, 0, t, c(1), cF, *a)] if 7.6*s.n < 2*s.m else [o.L('k_chave', t, o.ln, o.F1, 0, t, c(1), cF, *a, mod=s.mc), o.L('k_chaveG', t, o.ln, o.F1, o.L1, t, c(3), cF, *a)]      # graus altos: quase todos iriam para a variante grande
        return r+[o.L('k_chave2', t, o.ln, o.F1, t, c(2), cF, o.L0, 3, s.inv, s.z, o.ch, o.L1, c(4), o.tot), o.L('k_exato', t, o.ln, o.F1, o.L1, t, c(4), cF, s.m, s.pr, o.ch, o.mau, o.tot, 0)]
    def gera_pais(o, e, x):
        """Pais do lote por classe, em blocos de o.pais (o.V: classe -> blocos); devolve quantos por classe, ou None se o fundo acabou."""
        s = o.s; o.xs.poe(x); o.H.zera(); o.V.zera(); o.lp.c[3].value = len(x); o.lp.c[4].value = o.ld.c[1].value = s.m-e; o.vai(o.lp, o.ld)
        h = o.H.le(257).astype(np.int64); o.uso = max(o.uso, int(h[256])); s.raz[e] = max(s.raz.get(e, 0)*.9, h[256]*CH/len(x)); h[255] = 0; return h[:256] if h[256] <= o.nch else None
    def lote_(o, e, x, fim):
        h = o.gera_pais(e, x)
        if h is None: o.refeitas += 1; o.s.div.add((e, int(x[0]), len(x))); k = len(x)//2; assert k; o.lote_(e, x[:k], fim); o.lote_(e, x[k:], fim); return
        L = [(*divmod(c, 16), 0, int(h[c])) for c in sorted(np.nonzero(h)[0].tolist(), key=lambda c: (divmod(c, 16) not in o.s.od, c))]      # classes sem nucleo proprio por ultimo
        ch = (e, int(x[0]), len(x))      # o mesmo lote volta em toda varredura
        g = 0
        while L: L = o.rodadas(e, L, fim, ch, g); ch = None; g += 1
    def rodadas(o, e, L, fim, ch=None, g=0):
        """Dispara a cadeia de cada despejo sem esperar e so no fim le as contagens. Devolve os lancamentos que nao couberam na fila.
        Os despejos sao iguais pela previsao: a curva (pais, selecionados) que cada classe deste lote (ch) teve na varredura anterior ou, sem ela, a fracao media da classe."""
        s = o.s; mas, fr, pf, Y, tot = s.mas, s.fra(e).tolist(), s.per.get(ch, {}) if ch else {}, [], 0.
        for r, nl, i, h in L:
            p = pf.get(r*16+nl)
            if p and p[0][-1] == h: xs, ys = p[0], [y*mas for y in p[1]]
            else: xs, ys = [i, i+h], [0., h*math.comb(nl, r)*min(1., max(fr[r*16+nl if (r, nl) in s.od else 255]*mas, 1e-7))]
            Y.append((r, nl, xs, ys)); tot += ys[-1]
        lim = 1.001*tot/max(1, math.ceil(tot/ALVO/o.cF))*.7**max(0, g-3); D, M, esp, z = [], [], 0., []
        for r, nl, xs, ys in Y:
            i, y = xs[0], 0.
            while i < xs[-1]:
                k = xs[-1]-i if y+lim-esp >= ys[-1] else int(np.interp(y+lim-esp, ys, xs))-i
                if k < 1:
                    if M: D.append(M); M, esp = [], 0.; continue
                    k = 1
                yn = float(np.interp(i+k, xs, ys)); M.append((r, nl, i, k)); esp += yn-y; y = yn; i += k
        if M: D.append(M)
        novo = {}
        for a in range(0, len(D), LOGS):
            B = D[a:a+LOGS]
            for j, M in enumerate(B): o.cadeia(e, M); cp(des(o.log, 272*j), o.cnt, 272)
            g = o.log.le(272*len(B)).reshape(-1, 272); d = g[:, 16:].sum(0).astype(float); fo = np.zeros(256); o.nfl += len(B); o.nsel += int(g[:, 0].sum())
            for M, l in zip(B, g.tolist()):
                for r, nl, i, k in M:
                    c = r*16+nl; fo[c if (r, nl) in s.od else 255] += math.comb(nl, r)*k      # as classes sem nucleo proprio dividem o contador 255: sem isto a fracao delas nunca era aprendida e o despejo podia repetir para sempre
                    if ch and (r, nl) in s.od: p = novo.setdefault(c, ([0], [0.])); p[0].append(i+k); p[1].append(p[1][-1]+(l[16+c]+1e-3*k)/mas)      # a parcela pequena deixa a curva crescente
                n = l[11]
                if n < 256:
                    o.refeitas += 1; q = [x for x in M if (x[0]*16+x[1] if (x[0], x[1]) in s.od else 255) >= n]
                    if len(q) == len(M): r, nl, i, k = q[0]; assert k > 1 or len(q) > 1; q = [(r, nl, i, k//2), (r, nl, i+k//2, k-k//2)]+q[1:] if k > 1 else q[::-1]      # nem o primeiro coube
                    z += q
            f = s.fra(e); v = (fo*mas > 2e3) & (d > 0); f[v] = d[v]/fo[v]/mas
        if ch: s.per[ch] = novo
        return z
    def cadeia(o, e, L):
        s = o.s; o.cnt.zera(); ab = 0
        for r, nl, i, k in L:
            l = o.lf.get((r, nl))
            if l: l.c[3].value = i; l.c[6].value = k; l.n(k); o.vai(l); continue
            f = math.comb(nl, r)      # classes raras, sem nucleo proprio
            while k:
                if ab+f > o.cF: o.vai(o.le_); des(o.cnt, 10).zera(1); ab = 0
                a = min(k, (o.cF-ab)//f); o.vai(o.la(r, nl, i, a, e)); ab += a*f; i += a; k -= a
        if ab: o.vai(o.le_)
        o.vai(o.lk, *o.lc); o.nc += 1
        if o.lc and o.nc % 16 == 1: o.vai(o.lx)
    def chaves(o, n):
        """Chave de F1[:n] fora da varredura (fechamento)."""
        o.cnt.zera(); o.pn(n); o.vai(*o.l_chaves(0))
    def pn(o, n, i=1): ck(cu.cuMemsetD32Async(U64(o.cnt.p.value+4*i), C.c_uint(int(n)), C.c_size_t(1), fila()), 'memset')
class Motor:
    def __init__(s, n, avos, lote=int(E('LOTE', 1 << 16)), cF=int(E("CF", 2_000_000)), cpai=int(E('CPAI', 8 << 20)), ops=int(E("OPERARIOS", 4)), vram=None, frac=1.0):
        s.n, s.q, s.avos, s.frac, s.lote = n, n-2, Path(avos), frac, lote; g = s.g = GPU(); s.mod = g.compila(fonte(1), OBASE, Q=s.q); s.mods = {}; s.mi = None; s.mc = g.compila(fonte(1), OCH, Q=s.q, CHAVE=1); a = g.aloca; u8, u4 = np.uint64, np.uint32
        cb, ci = [], np.zeros(272, u4)
        for t in range(12):
            for r in range(17-(t == 11)):
                if t*16+r < 271: ci[t*16+r] = len(cb)
                if r <= t: cb += [sum(1 << i for i in c) for c in itertools.combinations(range(t), r)]
        s.cb, s.ci = g.poe(np.array(cb, np.uint16)), g.poe(ci); inv = np.full((4, 2048), np.nan, np.float32)
        for j, p in enumerate(PRI):
            for x in range(1, 2048): inv[j, x] = cen(pow(x, -1, p), p)
            inv[j, 0] = np.inf                                          # 1/0: vira NaN na reducao; nas outras tentativas distingue K infinito de caso incerto
        s.inv = g.poe(inv.ravel()); pm = np.zeros(4096, u8)
        for L in range(4096): o = [i for i in range(12) if L >> i & 1]+[i for i in range(12) if not L >> i & 1]; pm[L] = sum(v << (4*i) for i, v in enumerate(o))
        s.pm = g.poe(pm); s.pr = g.poe(np.array(PRI, u4)); od = []; s.od = {}
        for p, v in POSTOS.items():
            for nl in v:
                for r in ([0] if p == 0 and nl == 0 else [1] if p == 0 else [p]): o = ordem(r, nl); c = [x for x in o if x or not r]; assert len(set(c)) == len(c) == math.comb(nl, r) and all(x.bit_count() == r for x in c); s.od[r, nl] = (p, len(od)); od += o
        s.tod = g.poe(np.array(od, np.uint16)); s.perfil = False; s.raz = {}; s.warps = 48*g.sms//ops; s.op = [Operario(s, lote, cF, cpai) for _ in range(ops)]; s.pool = ThreadPoolExecutor(ops, initializer=g.entra); s.trava = threading.Lock(); s.M = int(min(vram or 1e18, g.livre()-float(E('FOLGA', 3e8))))//4096*4096; s.ar = a(s.M//8, u8)
    def usa(s, mi):
        """Regra do ultimo passo: 0, o vertice novo tem grau maximo; 1, grau minimo. As duas geram os mesmos grafos; muda so quantos pais e folhas custam."""
        s.mi = mi
        if mi not in s.mods: d = dict(MINIMO=1) if mi else {}; s.mods[mi] = {p: s.g.compila(fonte(0), OFAT[p], Q=s.q, POSTO=p, **d) for p in POSTOS}, s.g.compila(fonte(0), OPAIS, Q=s.q, PAIS=1, **d)
        s.mp, s.mg = s.mods[mi]
    def regra(s, m): return int(REGRA) if REGRA != 'auto' else int(LIMI[0]*s.n*(s.n-1)/2 <= m <= LIMI[1]*s.n*(s.n-1)/2)
    def tam(s, m):
        """(arestas, quantos) dos avos que podem dar filhos com m arestas."""
        if s.regra(m): serve = lambda e: any(max(-(-2*(m-d)//(s.n-1)), -(-2*e//s.q)) <= m-e-d <= s.q for d in range(1, 2*m//s.n+1))      # d: grau do vertice novo; o anterior tem o maior grau do pai
        else: serve = lambda e: 1 <= m-e <= 2*s.q+1 and (m-e)*s.q >= 4*e
        return [(e, p.stat().st_size//8) for e in range(s.q*(s.q-1)//2+1) if serve(e) and (p := s.avos/f'm{e}.bin').exists() and p.stat().st_size]
    def lotes(s, m, frac=None, bl=256):
        """(arestas, avos) de cada lote; o tamanho acompanha quantos pais cada avo vem dando. As divisas ficam gravadas na primeira varredura da faixa: com os mesmos lotes, vale a curva de cada um (ver rodadas)."""
        fr = frac or s.frac; cab = .85*s.op[0].nch*CH; quanto = lambda e: max(256, min(s.lote, int(cab/max(s.raz.get(e, 128.), 1e-3))//256*256)); chave = (m, fr, bl); arq = {}
        def le(e, i, k):
            if e not in arq:
                mm = np.memmap(s.avos/f'm{e}.bin', np.uint64, 'r'); nb = -(-len(mm)//bl); arq.clear(); arq[e] = mm, np.sort(np.random.default_rng(1000*m+e).choice(nb, max(1, round(nb*fr)), replace=False)) if fr < 1 else None
            mm, b = arq[e]; return np.array(mm[i:i+k]) if b is None else np.concatenate([mm[j*bl:(j+1)*bl] for j in b[i:i+k]])
        if chave in s.lot:
            nova = []
            for e, i, k in s.lot[chave]:
                x = le(e, i, k)
                if (e, int(x[0]), len(x)) in s.div and k > 1: h = k//2; y = le(e, i, h); nova += [(e, i, h), (e, i+h, k-h)]; yield e, y; yield e, x[len(y):]      # nao coube da outra vez: passa a ir em dois
                else: nova.append((e, i, k)); yield e, x
            s.lot[chave] = nova; return
        l = []
        for e, N in s.tam(m):
            i = 0; u = bl if fr < 1 else 1; fim = max(1, round(-(-N//bl)*fr)) if fr < 1 else N
            while i < fim: k = min(quanto(e)//u, fim-i); l.append((e, i, k)); yield e, le(e, i, k); i += k
        s.lot[chave] = l
    def fra(s, e):
        """Fracao das folhas que cai na fatia, por classe, dividida pela massa da fatia (s.mas): muda devagar de uma passada para a outra."""
        if e not in s.frs: s.frs[e] = s.frs[min(s.frs, key=lambda x: abs(x-e))].copy() if s.frs else np.full(256, 1.6)
        return s.frs[e]
    def prepara(s, m, lo, hi, mas=1.):
        """Fatia lo <= K < hi (limites em FP32), com a fracao mas dos grafos da faixa; o nucleo aceita DK a mais de cada lado."""
        if m != getattr(s, 'm', None):
            s.frs, s.per, s.lot, s.div = {}, {}, {}, set()
            if s.regra(m) != s.mi: s.raz = {}; s.usa(s.regra(m))
        c = [float(cen(pow(2*m, -1, p), p)) for p in PRI]; s.m, s.lo, s.hi = m, lo, hi; s.z = Pk((C.c_float*4)(*PRI), (C.c_float*4)(*[1/p for p in PRI]), (C.c_float*4)(*c)); s.f = Pf(1/(2*m), (lo+hi)/2, (hi-lo)/2+folga(s.mi, lo, hi), 2*m)
        s.mas = mas
    def varre(s, m, fim, nf=0, F=None, frac=None, bl=256, real=1):
        """Uma varredura da faixa m na fatia preparada. fim(operario, F, ch, pn) devolve os lancamentos que recebem os selecionados (pn: contagem na placa). Devolve [candidatos, soma das chaves, aceitos, aceitos proprios, candidatos proprios, soma dos proprios]; proprio: K direto em [lo, hi), sem a folga (so com real=1)."""
        s.nv = getattr(s, 'nv', 0)+1; s.fi = F; s.nf = nf; s.real = real; it = s.lotes(m, frac, bl)
        for o in s.op: o.tot.zera(); o.monta(fim)
        s.g.sinc()
        def trabalha(o):
            while True:
                with s.trava: x = next(it, None)
                if x is None: return
                o.lote_(*x, fim)
        if s.perfil: trabalha(s.op[0])
        else: [f.result() for f in [s.pool.submit(trabalha, o) for o in s.op]]
        s.g.sinc(); r = [sum(int(v) for v in c) for c in zip(*(o.tot.le() for o in s.op))]; r[1] %= 1 << 64; r[5] %= 1 << 64; u = [o.mau.le() for o in s.op]; assert not np.any(u), f'conferencia falhou: {u}'; return r
    def cortes(s, m):
        """Estimativa do total da faixa e dos quantis de K por amostra: (total, funcao quantil)."""
        T = sum(N for _, N in s.tam(m)); fr = min(1, 6e4/max(1, T))*s.frac; k0 = (s.n-1)**2/s.n-.001; nb = 1 << 20; H = s.g.aloca(nb, np.uint32).zera(); s.prepara(m, k0, KMAX); z = Pf(1/(2*m), k0, nb/8., 2*m)
        s.varre(m, lambda o, F, ch, pn: [o.L('k_histo', 1 << 14, o.ln, F, ch, 1 << 14, pn, o.cF, z, H, nb)], 0, None, fr, 16); h = H.le().astype(float); H.solta(); c = np.r_[0, np.cumsum(h)]; t = c[-1]/fr*s.frac
        return t, lambda q: f32(np.interp(q*c[-1], c, k0+np.arange(nb+1)*8./nb))
    @staticmethod
    def filtra(o, F, ch, pn): return [o.L('k_filtra', MAX, ch, MAX, pn, o.cF, o.s.fi, o.tot)]
    def plano(s, m, fixo=0, partes=0):
        """Passadas da faixa: lista de [lo, (meio,) hi], em quantis de K. Escolhe 1 ou 2 partes na primeira etapa pelo menor numero de varreduras."""
        T, q = s.cortes(m); npas, j = min(((fixo or max(1, math.ceil(T*1.05/(x*s.M*8))), j) for j, x in ((1, XF[0]), (2, XF[1])) if partes in (0, j)), key=lambda v: v[0]*(v[1]+1))
        l = [f32((s.n-1)**2/s.n-.001)]+[q(i/npas/j) for i in range(1, npas*j)]+[KMAX]; assert all(a < b for a, b in zip(l, l[1:])), 'cortes'; return [l[i*j:i*j+j+1] for i in range(npas)]
    def passada(s, m, npas, pas, K):
        """Memoria: [0,W1) B1 | [W1,W1+W2) B2 | resto: A2 e depois a lista. Na primeira etapa A1 ocupa [W1,W) e recomeca a cada parte da fatia; B1 acumula."""
        t0 = time.time(); s.nv = 0; lo, hi = K[0], K[-1]; W = s.M//8; W1, W2 = int(W*B1), int(W*B2); ar = s.ar; p = lambda i: ar.p.value+8*i; np_ = len(K)-1
        ar.zera(); f = Fi(p(W1), p(0), 0, W-W1, W1, 0, 0); conf = [0, 0]; reg = prop = 0
        for i in range(np_):
            if i: des(ar, W1).zera()
            s.prepara(m, K[i], K[i+1], 1/npas/np_); r = s.varre(m, s.filtra, 0, f); conf = [conf[0]+r[4], (conf[1]+r[5]) % 2**64]; reg += r[2]; prop += r[3]
        t1 = time.time()-t0; ini = W1; nf = 1; f = Fi(0, p(0), 0, 0, W1, 0, 1); s.prepara(m, lo, hi, 1/npas); todos = None
        if reg*(s1(reg/np_, W-W1, reg, W1)+EK) > .95*(W-W1)*8/12:
            des(ar, W1).zera(); f = Fi(p(W1+W2), p(0), p(W1), W-W1-W2, W1, W2, 1); r = s.varre(m, s.filtra, 1, f); assert r[4:] == conf, 'varredura divergente'; todos = r[:2]; ini = W1+W2; nf = 2; f = Fi(0, p(0), p(W1), 0, W1, W2, 2)
        cap = min((W-ini)*8//12//2*2, 2**32-2**25); ox, os_ = des(ar, ini), des(ar, ini+cap, np.dtype(np.uint32)); cg = s.g.aloca(2, np.uint32).zera(); r = s.varre(m, lambda o, F, ch, pn: [o.L('k_guarda', MAX, o.xr, F, ch, MAX, pn, o.cF, ox, os_, cap, cg)], nf, f, real=int(not todos)); assert r[:2] == todos if todos else r[4:] == conf, 'varredura divergente'; ns, cheia = (int(v) for v in cg.le()); cg.solta(); t2 = time.time()-t0
        if ns > cap or cheia: return s.divide(m, npas, pas, K)
        if hi == KMAX:
            s.prepara(m, KMAX-.01, 200., 1e-6)
            for o in s.op: o.nsel = 0
            s.varre(m, None); assert not any(o.nsel for o in s.op), 'ha grafo com K alem do limite'; s.prepara(m, lo, hi)      # nada acima da ultima fatia
        res = dict(guardados=ns, empates_K=0, repetidos=0, pontes=0); emp = []
        try: s.fecha(ox, os_, ns, ini, res, emp)
        except SemEspaco as x: print(f'm={m}, passada {pas}: {x}; a fatia vai em duas', flush=True); return s.divide(m, npas, pas, K)
        return dict(n=s.n, m=m, passada=pas, passadas=npas, regra=s.mi, K=K, candidatos=conf[0], soma=conf[1], registros=reg, proprios=prop, varreduras=s.nv, **res, distintos=prop-res['repetidos'], empates_D1=emp, ocupacao=round(ns/cap, 3), t_filtro1=round(t1, 1), t_varreduras=round(t2, 1), t_total=round(time.time()-t0, 1), nivel=1, vram=s.M, gpu=s.g.nome, codigo=codigo())
    def divide(s, m, npas, pas, K):
        """A lista nao coube: refaz a fatia em duas."""
        lo, hi = K[0], K[-1]; c = K[1] if len(K) == 3 else f32((lo+min(hi, lo+1.))/2); assert lo+4*DK[s.mi] < c < hi-4*DK[s.mi]; a, b = s.passada(m, npas, pas, [lo, c]), s.passada(m, npas, pas, [c, hi])
        for k in ('candidatos', 'soma', 'registros', 'proprios', 'varreduras', 'guardados', 'empates_K', 'repetidos', 'pontes', 'distintos', 'empates_D1', 't_filtro1', 't_varreduras', 't_total'): a[k] = a[k]+b[k]
        return {**a, 'K': K, 'soma': a['soma'] % 2**64, 'dividida': True}
    # ---------- fechamento: so a thread principal, com as filas do primeiro operario ----------
    def fecha(s, ox, os_, ns, ini, res, emp):
        """Reduz a lista a quem tem chave repetida (dois filtros na memoria ja livre), depois D1, grupos (K,D1) e isomorfismo. O K mod 2^49-81 confere a chave."""
        if not ns: return
        o = s.op[0]; _r = o._r; A = Arena(s.ar, (0, ini)); nw = max(1024, min(ini*3//4, ns*2)); fa, fb = A(nw, np.uint64).zera(), A(max(256, nw//4), np.uint64).zera(); f1 = Fi(fa.p.value, fb.p.value, 0, fa.n, fb.n, 0, 0); f2 = Fi(0, fb.p.value, 0, 0, fb.n, 0, 1); passo = min(o.nx, o.cF); nd = 0
        def itens(X, O, k): _r('k_itens', k, O, k, o.F1); _r('k_linhas', k, X, o.ln, k); o.chaves(k)
        for v in (0, 1):
            for i in range(0, ns, passo):
                k = min(passo, ns-i); X, O = des(ox, i), des(os_, i); itens(X, O, k); _r('k_h9', k, O, o.ch, k, o.mau)
                if not v: _r('k_filtra', MAX, o.ch, MAX, des(o.cnt, 1), o.cF, f1, o.tot); continue
                _r('k_passa', MAX, o.F1, o.ch, MAX, des(o.cnt, 1), o.cF, f2, o.F2, o.c2, des(o.cnt, 5)); j = int(o.cnt.le(1, 5)[0])
                if j: _r('k_volta', j, X, O, o.F2, j, o.F0, o.L0); cp(des(ox, nd), o.F0, j); cp(des(os_, nd), o.L0, j); nd += j
        assert not o.mau.le().any(), f'chave divergente na lista: {o.mau.le()}'; res['com_par'] = nd
        if not nd: return
        A = Arena(s.ar, (0, ini), (ini+nd, (os_.p.value-s.ar.p.value)//8)); res['com_par'] = nd; h, ok, hh = A(nd, np.int64), A(nd, np.int64), A(nd, np.uint64); H = A(nd//16+2, np.uint32); ix = A(nd, np.uint32); o.cnt.zera(); m = s.m
        for i in range(0, nd, 1 << 21): k = min(1 << 21, nd-i); _r('k_D1', k, des(ox, i), des(os_, i), des(ok, i), k, pow(2*m, -1, P), pow(2*m-2, -1, P), des(h, i), o.cnt)
        res['pontes'] = int(o.cnt.le(2)[1]); par = A(min(A.livre(np.uint64), 1 << 29), np.uint64); pk, res['empates_K'] = s.grupos(ok, nd, hh, ix, H, par)
        for i in range(0, nd, passo): k = min(passo, nd-i); itens(des(ox, i), des(os_, i), k); _r('k_junta', k, des(ok, i), o.ch, k)
        if s.grupos(ok, nd, hh, ix, H, None)[1] != res['empates_K']:      # K e guardado mod 2^49-81: com ~1e8 na lista, alguns pares coincidem ao acaso. Cada um e conferido com K exato
            o.cnt.zera(); _r('k_difere', pk, par, pk, ok, o.F0, 4096, o.cnt); c = int(o.cnt.le(1)[0]); assert 0 < c <= 4096, f'K igual com chave diferente: {c} pares'
            for w in o.F0.le(c): a, b = (kexato(int(ox.le(1, i)[0]), int(os_.le(1, i)[0]) & 0x7FFFFF, s.q) for i in (int(w) >> 32, int(w) & 0xFFFFFFFF)); assert a != b and (a-b).numerator % P == 0, 'K exato igual com chave diferente'
            res['acaso_K'] = c
        # o contrario (chave igual, K diferente) acontece ao acaso em faixas de mais de 1e9 grafos e so custa memoria
        np_, _ = s.grupos(h, nd, hh, ix, H, par)
        if not np_: return
        o.cnt.zera(); ruim = o.F0; fl = []
        for i in range(0, np_, o.cF): k = min(o.cF, np_-i); _r('k_iso', k, ox, os_, des(par, i), k, ruim, ruim.n, o.cnt); _r('k_pnuc', k, ox, os_, des(par, i), k, s.f, C.c_float(s.lo), C.c_float(s.hi), o.L0); fl.append(o.L0.le(k))
        nr = int(o.cnt.le(1)[0]); assert nr <= ruim.n; s.repete(par.le(np_), np.concatenate(fl), ruim.le(nr), ox, os_, res, emp)
    def repete(s, par, fl, ruim, ox, os_, res, emp):
        """Repeticoes de um mesmo grafo: so a menor (avo,S) conta, na passada em que o K direto dela cai. Grupos com par nao isomorfo sao decididos na CPU com o codigo original."""
        j = (par & np.uint64(0xFFFFFFFF)).astype(np.int64); i = (par >> np.uint64(32)).astype(np.int64); a, b = fl & 1, fl >> 1; esp = np.unique(np.r_[j[a != b], (ruim & np.uint64(0xFFFFFFFF)).astype(np.int64)]); q = np.isin(j, esp); rep = int(a[~q].sum())
        if len(esp):
            sys.path.insert(0, str(AQUI/'cpu')); from nucleo13 import novos; r0, k0 = np.unique(j[q], return_index=True); g = np.r_[j[q], r0]; it = np.r_[i[q], r0]; nu = np.r_[a[q], b[q][k0]]; X = np.array([ox.le(1, int(t))[0] for t in it]).astype(np.int64); R = np.array([os_.le(1, int(t))[0] for t in it]).astype(np.int64) & 0x7FFFFF
            d = np.lexsort((R, X, g)); g, X, R, nu = g[d], X[d], R[d], nu[d]; y = novos(X, R, np.r_[0, np.nonzero(np.diff(g))[0]+1, len(g)], s.q) == 1; rep += int(nu[~y].sum()); g, X, R = g[y], X[y], R[y]; k, c = np.unique(g, return_counts=True); emp += [[int(t), int(b_), int(c_)] for t, b_, c_ in zip(g, X, R) if t in set(k[c > 1])]
        res['repetidos'] += rep
    def grupos(s, h, ns, hh, ix, H, par):
        o = s.op[0]; nb = ns//16+1; H.zera(nb); o._r('k_conta', ns, h, ns, nb, H); c = np.cumsum(H.le(nb), dtype=np.uint64); assert int(c[-1]) == ns; c = c.astype(np.uint32); H.poe(np.r_[np.uint32(0), c[:-1]]); o._r('k_espalha', ns, h, ns, nb, H, hh, ix)
        o.cnt.zera(); o._r('k_grupo', nb, H, nb, hh, ix, par if par else 0, par.n if par else 0, o.cnt); r = o.cnt.le(2); 
        if par and r[0] > par.n: raise SemEspaco('fila de pares')
        return int(r[0]), int(r[1])
class SemEspaco(Exception): pass
def kexato(x, r, q):
    """K em fracao exata do grafo (avo x, r = S1<<12|S), com q vertices no avo."""
    from fractions import Fraction as Fr
    e = [(j, i) for i in range(q) for j in range(i) if x >> (i*(i-1)//2+j) & 1]+[(i, q) for i in range(q) if r >> 12 >> i & 1]+[(i, q+1) for i in range(q+1) if r >> i & 1]
    n = q+2; k = n-1; L = [[0]*n for _ in range(n)]
    for i, j in e: L[i][j] = L[j][i] = -1; L[i][i] += 1; L[j][j] += 1
    d = [L[i][i] for i in range(n)]; M = [[Fr(v) for v in L[i][:k]]+[Fr(i == j) for j in range(k)] for i in range(k)]
    for c in range(k):
        v = 1/M[c][c]; M[c] = [y*v for y in M[c]]
        for i in range(k):
            if i != c and M[i][c]: f = M[i][c]; M[i] = [y-f*z for y, z in zip(M[i], M[c])]
    return sum(M[i][k+i]*d[i] for i in range(k))-sum(M[i][k+j]*d[i]*d[j] for i in range(k) for j in range(k))/sum(d)
class Arena:
    """Pedacos de s.ar (em palavras de 8 bytes), tirados dos trechos livres [i, fim)."""
    def __init__(s, b, *trechos): s.b, s.t = b, [list(t) for t in trechos if t[1] > t[0]]
    def livre(s, t): return max(f-i for i, f in s.t)*8//np.dtype(t).itemsize
    def __call__(s, n, t):
        t = np.dtype(t); w = (int(n)*t.itemsize+7)//8; c = [x for x in s.t if x[1]-x[0] >= w]
        if not c: raise SemEspaco(f'fechamento: faltam {w*8/1e9:.2f} GB')
        x = min(c, key=lambda x: x[1]-x[0]); r = des(s.b, x[0], t); r.n = int(n); x[0] += w; return r      # o menor trecho em que cabe
def s1(n, wa, nb, wb):
    """Fracao que passa pelo primeiro par de filtros: n chaves em cada enchimento de A1 (wa palavras), nb ao todo em B1 (wb palavras), 4 e 5 bits por chave, palavras de 64 bits com ocupacao de Poisson."""
    J = np.arange(200); L = np.array([math.lgamma(j+1) for j in J]); p = lambda l, k: float((np.exp(-l+J*math.log(max(l, 1e-9))-L)*(1-(1-1/64)**(k*J))**k).sum()); a = float(np.mean([p(x, 4) for x in np.linspace(0, n/wa, 30)])); return 1.02*(a+(1-a)*p(a*nb/wb, 5))
if __name__ == '__main__':
    n = int(sys.argv[1]); saida = Path(sys.argv[3]); fixo = int(sys.argv[5]) if len(sys.argv) > 5 else 0; assert __debug__ and 5 <= n <= 13; saida.mkdir(parents=True, exist_ok=True); s = Motor(n, sys.argv[2], vram=float(E('VRAM', 0)) or None)
    for m in eval(sys.argv[4]):
        plano = saida/f'm{m}.plano'
        if plano.exists(): d = json.loads(plano.read_text()); assert d['codigo'] in (codigo(), *ANTIGO) and d['regra'] == s.regra(m), f'{plano}: feito por outro codigo ou outra regra'; lim = d['K']      # todas as passadas da faixa com a mesma regra: na divisa, o K direto depende de qual copia do grafo e gerada
        else: lim = s.plano(m, fixo, int(E('PARTES', 0))); plano.write_text(json.dumps(dict(K=lim, regra=s.regra(m), codigo=codigo())))      # se nao couber, a passada se divide sozinha
        npas = len(lim)
        for pas in range(npas):
            f = saida/f'm{m}_{pas}de{npas}.json'
            if f.exists(): assert json.loads(f.read_text())['codigo'] in (codigo(), *ANTIGO), f'{f}: feito por outro codigo'; continue
            r = s.passada(m, npas, pas, lim[pas]); t = f.with_suffix('.tmp'); t.write_text(json.dumps(r)); t.replace(f); print(time.strftime('%H:%M:%S'), {k: v if k != 'empates_D1' else len(v) for k, v in r.items() if k not in ('codigo', 'n', 'soma', 'vram', 'gpu', 'nivel')}, flush=True)
