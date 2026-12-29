"""Ultima fatia da faixa 42 (K ate 40): qual varredura perde grafos e com que folga"""
import motor4; from motor4 import *
s = Motor(13, sys.argv[1]); m = 42; s.regra(m); K0, K1, K2 = json.loads(Path('nuvem13/r13/m42.plano').read_text())['K'][24]
def v(lo, hi, d, mas):
    motor4.folga = lambda mi, a, b: d; t = time.time(); s.prepara(m, lo, hi, mas); r = s.varre(m, lambda *a: [], 0, None); print(f'[{lo:.7f},{hi:.7f}) folga {d:g}: {r[4]} soma {r[5]:x} {time.time()-t:.0f} s', flush=True)

for d in (6e-5, 1e-3): v(K1, K2, d, 1/50)
v(K0, K2, 6e-5, 1/25)
