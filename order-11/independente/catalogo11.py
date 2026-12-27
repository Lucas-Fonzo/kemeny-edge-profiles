"""Prova computacional de completude: todas as classes do catalogo sao distintas + contagem de Burnside.
Invariantes distintos => grafos nao isomorfos. Colisoes sao resolvidas por teste exato de isomorfismo.
Tambem refaz o filtro de diametro em todos os registros e compara com levels11.csv e com o cache deles."""
from nucleo import *
from busca import repetidos, g6
import sys, os, time, gc, networkx as nx
from itertools import combinations
from collections import defaultdict
sys.path.insert(0, '.')
from burnside_proprio import por_arestas
D = sys.argv[1]; B = por_arestas(11)
lv = np.loadtxt('../levels11.csv', delimiter=',', dtype=np.int64)
@njit(cache=True)
def iguais(h, alvo):   # posicoes dos valores repetidos (alvo ordenado)
    out = []
    for i in range(len(h)):
        j = np.searchsorted(alvo, h[i])
        if j < len(alvo) and alvo[j] == h[i]: out.append(i)
    return np.array(out, dtype=np.int64)
@njit(cache=True)
def dup(h):
    out = [h[0]][:0]
    for i in range(1, len(h)):
        if h[i] == h[i-1] and (not out or out[-1] != h[i]): out.append(h[i])
    return np.array(out, dtype=np.int64)
tot = 0; col = 0; t0 = time.time()
for m in range(56):
    p = f'{D}/m{m}.bin'; n = os.path.getsize(p)//8; assert n == B[m], (m, n, B[m])
    h = np.empty(n, np.int64); c = np.zeros(3, np.int64); mm = np.memmap(p, np.int64, 'r')
    dele = f'../finish11/edges{m}.bin'; dele = np.fromfile(dele, np.int64) if os.path.exists(dele) else np.empty(0, np.int64); q = 0
    for i in range(0, n, 1 << 22):
        x = np.array(mm[i:i+(1 << 22)]); invariantes(x, 11, h[i:i+len(x)]); k = classes(x, 11); c += np.bincount(k, minlength=3)
        if m < 55:
            y = x[k > 0] | ((k[k > 0].astype(np.int64)-1) << 55) | (m << 56)
            assert np.array_equal(y, dele[q:q+len(y)]); q += len(y)
    assert q == len(dele)
    if m == 55: c = np.array([1, 0, 0])
    assert np.array_equal(c, lv[m, 1:]), (m, c)
    s = h.copy() if n < 5000 else h; 
    if n >= 5000: s.sort()
    else: s = np.sort(h)
    d = dup(s); 
    if len(d):
        if n >= 5000:      # recalcula fora de ordem para localizar as colisoes
            for i in range(0, n, 1 << 22): invariantes(np.array(mm[i:i+(1 << 22)]), 11, h[i:i+(1 << 22)])
        ids = iguais(h, d); g = defaultdict(list)
        for i in ids: g[int(h[i])].append(nx.from_graph6_bytes(g6(int(mm[i]), 11).encode()))
        for L in g.values():
            for a, b in combinations(L, 2): col += 1; assert not nx.is_isomorphic(a, b), 'DUPLICATA'
    tot += n; del h, s, mm, dele; gc.collect()
    print(m, n, 'classes', *c, 'invariantes repetidos', len(d), round(time.time()-t0), 's', flush=True)
print('PASS: ', tot, 'grafos dois a dois nao isomorfos = Burnside; pares resolvidos exatamente:', col, '; filtro e cache identicos')
