"""Repeticao independente da busca de ordem 11, diametro dois, faixa a faixa."""
from busca import *
import sys, json, time, gc, os
D = sys.argv[1]; faixas = eval(sys.argv[2]); tot = np.zeros(4, np.int64); t0 = time.time()
for m in faixas:
    mm = np.memmap(f'{D}/m{m}.bin', np.int64, 'r'); L = []
    for i in range(0, len(mm), 1 << 22):
        x = np.array(mm[i:i+(1 << 22)]); L.append(x[classes(x, 11) > 0])
    xs = np.concatenate(L); del L
    if not len(xs): continue
    a, b, gr = busca(xs, 11, m); r = json.load(open(f'../finish11/m{m}.json'))
    assert len(xs) == r['n'] and b == r['exact'] and len(gr) == len(r['ties']), (m, len(xs), b, len(gr), r)
    p, s = separacoes(gr, 11); tot += [len(xs), b, len(gr), len(s)]
    print(m, len(xs), 'triados', a, 'empates (m,K)', b, 'grupos D1', len(gr), round(time.time()-t0), 's', flush=True); del xs; gc.collect()
print('TOTAL faixas', faixas, 'grafos, empates K, grupos D1, separacoes', *tot)
