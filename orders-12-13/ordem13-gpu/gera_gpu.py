"""Geracao em GPU: dado um lote de avos, deixa na placa familias, filhos e K."""
from gpu import *
P = 562949953421231
class Gerador:
    def __init__(s, q, g=None, lote=1 << 18, cpai=6_000_000, cch=48_000_000, **defs):
        s.g = g or GPU(); s.q = q; s.mod = s.g.compila((AQUI/'nucleo.cu').read_text(encoding='utf8'), Q=q, **defs); s.lote, s.cpai, s.cch, s.cfe = lote, cpai, cch, cch//2; a = s.g.aloca
        s.xs = a(lote, np.uint64); s.pais = a(cpai, np.uint64); s.fam = a(2*cpai, np.uint64); s.fa = a(cpai, np.uint32); s.ch = a(cch, np.uint32); s.fe = a(s.cfe, np.uint64); s.K = a(cch, np.int64); s.cnt = a(8, np.uint32); s.t = {}
        s.H = a(4096, np.uint32); s.viv = a(1, np.uint64); s.perfil = False
    def _r(s, nome, n, *args, **k):
        if s.perfil: import time; s.g.sinc(); t = time.perf_counter()
        s.mod(nome, n, *args, **k)
        if s.perfil: s.g.sinc(); s.t[nome] = s.t.get(nome, 0)+time.perf_counter()-t
    def roda(s, x, m1, m, K=True):
        """Devolve (pais, familias, filhos com mortos) ou None se alguma fila encheu (divida o lote)."""
        assert len(x) <= s.lote; s.xs.poe(x); s.cnt.zera(); s._r('k_pais', len(x), s.xs, len(x), m1, m, s.pais, s.cpai, s.cnt); np_ = int(s.cnt.le(1)[0])
        if np_ > s.cpai: return None
        s._r('k_filhos', np_, s.xs, s.pais, np_, m1, m, s.fam, s.cpai, s.ch, s.cch, s.fe, s.cfe, s.fa, s.cnt); c = s.cnt.le(5).astype(np.int64)
        if c[2] > s.cch or c[3] > s.cfe: return None
        s._r('k_lento', c[3], s.xs, s.pais, s.fam, s.ch, s.fe, c[3], m1, m); s._r('k_autom', c[4], s.xs, s.pais, s.fam, s.ch, s.fa, c[4], m1, m)
        if K: s._r('k_K', c[1], s.xs, s.pais, s.fam, s.ch, c[1], m1, m, pow(2*m, -1, P), s.K)
        s.c = c; return int(c[0]), int(c[1]), int(c[2])
    def tudo(s, x, m1, m):
        """Todos os filhos do lote: K e registro (avo<<24 | S1<<12 | S)."""
        r = s.roda(x, m1, m)
        if r is None: a, b = s.tudo(x[:len(x)//2], m1, m), s.tudo(x[len(x)//2:], m1, m); return np.r_[a[0], b[0]], np.r_[a[1], b[1]+(np.uint64(len(x)//2) << np.uint64(24))]
        if not r[2]: return np.empty(0, np.uint64), np.empty(0, np.uint64)
        oK = s.g.aloca(r[2], np.uint64); oR = s.g.aloca(r[2], np.uint64); s.cnt.zera(); s._r('k_lista', r[1], s.pais, s.fam, s.ch, s.K, r[1], oK, -1, oK, oR, r[2], s.cnt); n = int(s.cnt.le(1)[0]); a = oK.le(n), oR.le(n); oK.solta(); oR.solta(); return a
