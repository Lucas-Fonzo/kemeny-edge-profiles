"""GPU contra CPU (ordem13/nucleo13+nucleo12): mesma lista (avo, S1, S, K), elemento a elemento, e K contra kgeral.
NUMBA_OPT=0 compara o invariante correto; sem ela, o modo compativel com o erro do LLVM (README).
Uso: python compara.py n AVOS faixas avos_por_m1"""
import os, sys, time
os.environ['K12_THREADS'] = '2'; COMPAT = os.environ.get('NUMBA_OPT') != '0'; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cpu'))
from nucleo13 import *
from gera_gpu import *
@njit(parallel=True, cache=True)
def ger(xs, rs, q, out):
    for b in prange((len(xs)+255)//256):
        a = np.zeros(q+2, np.int64); a2 = np.zeros(q+2, np.int64); e = np.zeros(q+2, np.int64); M = np.zeros((2, q+2, q+3), np.int64)
        for i in range(b*256, min(len(xs), (b+1)*256)): neto(xs[i], rs[i] & 0xFFFFFF, q, a, a2, e); out[i] = kgeral(e, q+2, M)
n, av, ms, na = int(sys.argv[1]), Path(sys.argv[2]), eval(sys.argv[3]), int(sys.argv[4]); q = n-2; G = Gerador(q, lote=1 << 16, cpai=2_000_000, cch=12_000_000, **({'COMPAT': 1} if COMPAT else {})); sA, pA = tabela(q); sB, pB = tabela(q+1); tot = 0; tg = tc = 0
for m in ms:
    f = 0
    for m1 in range(q*(q-1)//2+1):
        if m-m1 < 4 or m-m1 > 2*q+1 or (m-m1)*q < 4*m1 or not (av/f'm{m1}.bin').exists() or not (av/f'm{m1}.bin').stat().st_size: continue
        mm = np.memmap(av/f'm{m1}.bin', np.int64, 'r'); x = np.array(mm[np.sort(np.random.default_rng(97*m+m1).choice(len(mm), min(len(mm), na), replace=False))]); t = time.perf_counter(); K, R = G.tudo(x, m1, m); tg += time.perf_counter()-t; o = np.argsort(R); K = K[o].astype(np.int64); R = R[o].astype(np.int64)
        t = time.perf_counter(); nb = -(-len(x)//64); cap = max(4096, 3*len(K)//nb)
        while True:
            Kc = np.empty(nb*cap, np.int64); Rc = np.empty(nb*cap, np.int64); c = np.zeros(nb, np.int64); me = np.zeros(nb, np.int64); gera(x, 0, q, m1, m, sA, pA, sB, pB, 64, cap, Kc, Rc, c, me)
            if c.max() <= cap: break
            cap = int(c.max())
        w = (np.arange(cap)[None, :] < c[:, None]).ravel(); Kc = Kc[w]; Rc = Rc[w]; Rc = ((Rc >> 23) << 24) | (Rc & 0x7FFFFF); o = np.argsort(Rc); Kc = Kc[o]; Rc = Rc[o]; tc += time.perf_counter()-t
        assert np.array_equal(R, Rc), ('conjuntos diferentes', m, m1, len(R), len(Rc)); assert np.array_equal(K, Kc), ('K diferente de kfilhos', m, m1)
        g = np.empty(len(K), np.int64); ger(x[R >> 24], R, q, g); assert np.array_equal(g, K), ('K diferente de kgeral', m, m1); f += len(K)
    tot += f; print(f'm={m}: {f} filhos identicos', flush=True)
print(f'PASS n={n} {"compativel" if COMPAT else "correto"}: {tot} grafos; geracao, K por kfilhos e K por kgeral iguais. GPU {tg:.1f}s, CPU {tc:.1f}s (2 threads, maquina dividida)')
