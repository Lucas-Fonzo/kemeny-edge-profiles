"""Geracao em GPU: dado um lote de avos, deixa na placa familias, filhos e K."""
from gpu import *
P = 562949953421231
class Gerador:
    def __init__(s, q, g=None, lote=1 << 18, cpai=4_000_000, cch=48_000_000, **defs):
        s.g = g or GPU(); s.q = q; s.mod = s.g.compila((AQUI/'nucleo.cu').read_text(encoding='utf8'), Q=q, **defs); assert cpai*924 < 2**32; s.lote, s.cpai, s.cch, s.cfe = lote, cpai, cch, cch//2; a = s.g.aloca
        s.xs = a(lote, np.uint64); s.pais = a(cpai, np.uint64); s.fam = a(2*cpai, np.uint64); s.fa = a(cpai, np.uint32); s.ch = a(cch, np.uint32); s.fe = a(s.cfe, np.uint64); s.K = a(cch, np.int64); s.cnt = a(8, np.uint32); s.t = {}
        s.H = a(4096, np.uint32); s.viv = a(1, np.uint64); s.perfil = False; s.jan = 1 << 14; s.nj = s.refeitas = 0
    def _r(s, nome, n, *args, **k):
        if s.perfil: import time; s.g.sinc(); t = time.perf_counter()
        s.mod(nome, n, *args, **k)
        if s.perfil: s.g.sinc(); s.t[nome] = s.t.get(nome, 0)+time.perf_counter()-t
    def roda(s, x, m1, m, K=True):
        """Gera os filhos de m arestas do lote x, em janelas de pais que cabem nas filas. Produz (pais, familias, filhos com mortos); a janela atual fica em s.pj."""
        assert len(x) <= s.lote; s.xs.poe(x); s.cnt.zera(); s._r('k_pais', len(x), s.xs, len(x), m1, m, s.pais, s.cpai, s.cnt); np_ = int(s.cnt.le(1)[0])
        if np_ > s.cpai: assert len(x) > 1; h = len(x)//2; yield from s.roda(x[:h], m1, m, K); yield from s.roda(x[h:], m1, m, K); return
        i = 0
        while i < np_:                                              # ate cpai pais x 924 filhos < 2^32: o contador nao da a volta
            k = min(s.jan, np_-i); s.pj = des(s.pais, i); s.cnt.zera(); s._r('k_filhos', k, s.xs, s.pj, k, m1, m, s.fam, s.cpai, s.ch, s.cch, s.fe, s.cfe, s.fa, s.cnt); c = s.cnt.le(5).astype(np.int64); s.nj += 1
            if c[2] > s.cch or c[3] > s.cfe: assert k > 1; s.jan = max(1, min(int(k*.8*min(s.cch/c[2], s.cfe/max(1, c[3]))), k-1)); s.refeitas += 1; continue
            s._r('k_lento', c[3], s.xs, s.pj, s.fam, s.ch, s.fe, c[3], m1, m); s._r('k_autom', c[4], s.xs, s.pj, s.fam, s.ch, s.fa, c[4], m1, m)
            if K: s._r('k_K', c[1], s.xs, s.pj, s.fam, s.ch, c[1], m1, m, pow(2*m, -1, P), s.K)
            i += k; s.jan = min(s.cpai, max(s.jan, int(k*min(4, .75*s.cch/max(1, c[2])))) if c[2] < .6*s.cch else s.jan)
            if c[2]: yield k, int(c[1]), int(c[2])
    def tudo(s, x, m1, m):
        """Todos os filhos do lote: K e registro (avo<<24 | S1<<12 | S). So sem divisao do lote."""
        a, b = [], []
        for r in s.roda(x, m1, m): oK = s.g.aloca(r[2], np.uint64); oR = s.g.aloca(r[2], np.uint64); s.cnt.zera(); s._r('k_lista', r[1], s.pj, s.fam, s.ch, s.K, r[1], oK, -1, oK, oR, r[2], s.cnt); n = int(s.cnt.le(1)[0]); a.append(oK.le(n)); b.append(oR.le(n)); oK.solta(); oR.solta()
        return np.concatenate(a or [np.empty(0, np.uint64)]), np.concatenate(b or [np.empty(0, np.uint64)])
def des(b, i): r = object.__new__(Buf); r.n, r.t, r.p = b.n-i, b.t, U64(b.p.value+i*b.t.itemsize); return r
