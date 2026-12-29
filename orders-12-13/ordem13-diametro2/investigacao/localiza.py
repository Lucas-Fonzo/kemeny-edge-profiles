import motor4; from motor4 import *
from collections import Counter
CH=0x8dcc5761ea00; M64=2**64-1
def emb(x): x^=x>>30; x=x*0xBF58476D1CE4E5B9&M64; x^=x>>27; x=x*0x94D049BB133111EB&M64; return x^(x>>31)
s = Motor(13, sys.argv[1]); m = 41; s.regra(m); K0, K1, K2 = json.loads(Path('nuvem13/r13/m41.plano').read_text())['K'][17]
W1 = 1 << 20; ar = s.ar; b = des(ar, 0, np.dtype(np.uint64)); x = np.zeros(W1, np.uint64); h = emb((emb(CH)+2) & M64); v = 0; y = h & 0xFFFFFFFF
for _ in range(5): v |= 1 << (y & 63); y >>= 6
x[(h*W1) >> 64] = v; b.poe(x); cap = 100000; ox, os_ = des(ar, W1), des(ar, W1+cap, np.dtype(np.uint32)); f = Fi(0, ar.p.value, 0, 0, W1, 0, 1)
for lo, hi, d in ((K0, K1, 4e-5), (K1, K2, 4e-5), (K0, K2, 1e-5)):
    motor4.DK = (d, d); cg = s.g.aloca(2, np.uint32).zera(); t = time.time(); s.prepara(m, lo, hi, 1/24); r = s.varre(m, lambda o, F, ch, pn: [o.L('k_guarda', MAX, o.xr, F, ch, MAX, pn, o.cF, ox, os_, cap, cg)], 1, f); n = int(cg.le()[0])
    X = [(int(a), int(c)) for a, c in zip(ox.le(n), os_.le(n))] if n else []; print(f'[{lo:.7f},{hi:.7f}) folga {d:g}: proprios {r[4]} soma {r[5]:x}, {time.time()-t:.0f} s, refeitas {sum(o.refeitas for o in s.op)}', n, X[:20], flush=True)
