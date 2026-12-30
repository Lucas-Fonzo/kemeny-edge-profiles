"""Geracao em GPU: dado um lote de avos, deixa na placa familias, filhos e K."""
from gpu import *
P = 562949953421231; FQ = os.environ.get('FQ', '1') == '1'
class Gerador:
    def __init__(s, q, g=None, lote=1 << 18, cpai=4_000_000, cch=48_000_000, pq=(26, 5), **defs):
        s.g = g or GPU(); s.q = q; s.mod = s.g.compila((AQUI/'nucleo.cu').read_text(encoding='utf8'), Q=q, **{**eval(os.environ.get('DEFS', '{}')), **defs}); assert cpai*924 < 2**32; s.lote, s.cpai, s.cch, s.cfe = lote, cpai, cch, cch//2; a = s.g.aloca
        s.xs = a(lote, np.uint64); s.pais = a(cpai, np.uint64); s.fam = a(2*cpai, np.uint64); s.fa = a(cpai, np.uint32); s.ch = a(cch, np.uint32); s.fe = a(s.cfe, np.uint64); s.K = a(cch, np.int64); s.cnt = a(8, np.uint32); s.t = {}
        s.H = a(4096, np.uint32); s.viv = a(1, np.uint64); s.perfil = False; s.velho = os.environ.get('VELHO') == '1'; s.ho = a(12288, np.uint32); s.pm = a(cpai, np.uint32); s.nd = a(2*cch, np.uint64); s.pq = pq; s.mq = s.g.compila((AQUI/'nucleo.cu').read_text(encoding='utf8'), Q=q, PQB=pq[0], PQC=pq[1], **defs); s.fam2 = a(2*cpai, np.uint64); s.c2 = cch//2; s.ch2 = a(s.c2, np.uint32); s.nz = a(1, np.uint32); s.lz = a(1 << 20, np.uint64); s.mau = a(1, np.uint32); s.mau.zera(); s.indef = 0; s.F, s.C = s.fam, s.ch; s.cG = int(os.environ.get('CG', 1 << 16)); s.bl = eval(os.environ.get('BL', '{}')); s.Gm = a(s.cG*((q+1)*(q+2)+4), np.uint64); s.Jm = a(s.cG*((q+1)*(q+2)//2+3), np.uint64); s.jan = 1 << 14; s.nj = s.refeitas = 0
    def _r(s, nome, n, *args, mod=None, **k):
        if s.perfil: import time; s.g.sinc(); t = time.perf_counter()
        (mod or s.mod)(nome, n, *args, bloco=s.bl.get(nome[:5], 256), **k)
        if s.perfil: s.g.sinc(); nome += '~'*(mod is not None); s.t[nome] = s.t.get(nome, 0)+time.perf_counter()-t
    def calcK(s, fam, ch, nf, nc, m1, m, mod=None):
        """K de todos os filhos em s.K: i64 mod P ou, com mod=s.mq, u32 mod PQ."""
        s.ho.zera(); s._r('k_ordem', nf, fam, nf, s.ho, 0); h = s.ho.le(); a = np.r_[0, np.cumsum(h)]; assert a[-1] == nf; s.ho.poe(a[:-1].astype(np.uint32)); s._r('k_ordem', nf, fam, nf, s.ho, s.pm); iv = pow(2*m, -1, (1 << s.pq[0])-s.pq[1] if mod else P); mod and s.nz.zera()
        for r in range(s.q+1):
            for i0 in range(int(a[r*1024]), int(a[(r+1)*1024]), s.cG):
                p_ = des(s.pm, i0); k = min(s.cG, int(a[(r+1)*1024])-i0); FQ and mod and s._r('k_famq', k, s.xs, s.pj, fam, ch, p_, k, m1, m, iv, s.Gm, mod=mod); (FQ and mod) or (s._r('k_adj', k, s.xs, s.pj, fam, p_, k, m1, m, s.Jm), s._r('k_fam', k, fam, ch, p_, k, iv, s.Jm, s.Gm, mod=mod)); s._r(f'k_K{r if r < 7 else 0}', k, fam, ch, p_, k, s.Gm, s.nd, s.nz, s.lz, s.lz.n, mod=mod)
        ni = min(nc, max(1 << 15, nc//64)); s._r('k_inv', ni, s.nd, ni, nc, s.K, s.K, mod=mod)
        if mod:
            z = int(s.nz.le()[0]); assert z <= s.lz.n; s.indef += z
            if z: s._r('k_indef', z, s.xs, s.pj, fam, ch, s.lz, z, m1, m, s.K, s.mau, mod=mod)
    def confere(s): assert not s.mau.le()[0], 'K exato fora do intervalo'
    def roda(s, x, m1, m, K=True, fat=None):
        """Gera os filhos de m arestas do lote x, em janelas de pais que cabem nas filas. Produz (pais, familias, filhos com mortos); a janela atual fica em s.pj."""
        assert len(x) <= s.lote; s.xs.poe(x); s.cnt.zera(); s._r('k_pais', len(x), s.xs, len(x), m1, m, s.pais, s.cpai, s.cnt); np_ = int(s.cnt.le(1)[0])
        if np_ > s.cpai: assert len(x) > 1; h = len(x)//2; yield from s.roda(x[:h], m1, m, K, fat); yield from s.roda(x[h:], m1, m, K, fat); return
        i = 0
        while i < np_:                                              # ate cpai pais x 924 filhos < 2^32: o contador nao da a volta
            jw = min(s.jan, np_-i); k = jw; s.pj = des(s.pais, i); s.cnt.zera(); s._r('k_filhos', k, s.xs, s.pj, k, m1, m, s.fam, s.cpai, s.ch, s.cch, s.fe, s.cfe, s.fa, s.cnt); c = s.cnt.le(5).astype(np.int64); s.nj += 1
            if c[2] > s.cch or c[3] > s.cfe: assert k > 1; s.jan = max(1, min(int(k*.8*min(s.cch/c[2], s.cfe/max(1, c[3]))), k-1)); s.refeitas += 1; continue
            s._r('k_lento', c[3], s.xs, s.pj, s.fam, s.ch, s.fe, c[3], m1, m); s._r('k_autom', c[4], s.xs, s.pj, s.fam, s.ch, s.fa, c[4], m1, m); s._r('k_conexo', c[1], s.xs, s.pj, s.fam, s.ch, c[1], m1, m)
            if K and s.velho: s._r('k_K', c[1], s.xs, s.pj, s.fam, s.ch, c[1], m1, m, pow(2*m, -1, P), s.K)
            s.F, s.C, r = s.fam, s.ch, (int(c[1]), int(c[2]))
            if K and not s.velho and c[2]:
                if fat: s.calcK(s.fam, s.ch, *r, m1, m, s.mq); s.cnt.zera(); s._r('k_sel', r[0], s.fam, s.ch, s.K, r[0], fat[0], fat[1], s.fam2, s.ch2, s.c2, s.cnt, fat[2]); r = tuple(int(v) for v in s.cnt.le(2)); assert r[1] <= s.c2; s.F, s.C = s.fam2, s.ch2
                if r[1]: s.calcK(s.F, s.C, *r, m1, m)
            k = jw; i += k; s.jan = min(s.cpai, max(s.jan, int(k*min(4, .75*s.cch/max(1, c[2])))) if c[2] < .6*s.cch else s.jan)
            if r[1]: yield k, *r
    def tudo(s, x, m1, m):
        """Todos os filhos do lote: K e registro (avo<<24 | S1<<12 | S). So sem divisao do lote."""
        a, b = [], []
        for r in s.roda(x, m1, m): oK = s.g.aloca(r[2], np.uint64); oR = s.g.aloca(r[2], np.uint64); s.cnt.zera(); s._r('k_lista', r[1], s.pj, s.fam, s.ch, s.K, r[1], oK, -1, oK, oR, r[2], s.cnt); n = int(s.cnt.le(1)[0]); a.append(oK.le(n)); b.append(oR.le(n)); oK.solta(); oR.solta()
        return np.concatenate(a or [np.empty(0, np.uint64)]), np.concatenate(b or [np.empty(0, np.uint64)])
def des(b, i): r = object.__new__(Buf); r.n, r.t, r.p = b.n-i, b.t, U64(b.p.value+i*b.t.itemsize); return r
