"""Controle positivo: sem filtro de diametro, a ordem 11 deve dar exatamente os grupos (K,D1) da busca geral anterior."""
import json, sys
from pathlib import Path
from collections import defaultdict
import networkx as nx
def g(x, S=None):
    E = [(j, i) for i in range(11) for j in range(i) if x >> (i*(i-1)//2+j) & 1] if S is None else [(j, i) for i in range(10) for j in range(i) if x >> (i*(i-1)//2+j) & 1]+[(j, 10) for j in range(10) if S >> j & 1]
    G = nx.Graph(E); return G
tg = 0
for m in range(10, 56):
    f = Path(sys.argv[1])/f'm{m}_0de1.json'
    if not f.exists(): continue
    r = json.loads(f.read_text()); v = json.loads((Path('../separadores-11/faixas')/f'm{m}.json').read_text()); assert not r['diametro_dois']
    assert r['distintos'] == v['conexos'], (m, r['distintos'], v['conexos'])
    A = defaultdict(list); [A[h].append(g(x, S)) for h, x, S in r['empates_D1']]; A = list(A.values()); B = [[g(x) for x in q] for q in v['grupos']]
    H = lambda q: tuple(sorted(nx.weisfeiler_lehman_graph_hash(z, iterations=4) for z in q)); ix = defaultdict(list); [ix[H(q)].append(q) for q in B]; assert len(A) == len(B)
    igual = lambda p, q: len(p) == len(q) and all(sum(nx.is_isomorphic(a, b) for b in q) == 1 for a in p)
    for p in A:
        L = ix[H(p)]; i = next(i for i, q in enumerate(L) if igual(p, q)); L.pop(i)
    tg += len(A); print(m, 'conexos', r['distintos'], 'grupos D1 identicos', len(A), flush=True)
print('PASS grupos', tg)
