"""Todos os separadores conexos de ordem 11 com 14<=m<=18, com diametro; confirma os de diametro 3 com fracoes exatas."""
from busca import *
from t_nucleo import K_chegada
import sys, networkx as nx
from collections import Counter
D = sys.argv[1]; c = Counter(); n3 = []
for m in range(14, 19):
    x = np.fromfile(f'{D}/m{m}.bin', np.int64)
    _, s = separacoes(busca(x, 11, m)[2], 11)
    for u, v in s:
        G = [nx.from_graph6_bytes(g6(z, 11).encode()) for z in (u, v)]; d = tuple(sorted(map(nx.diameter, G))); c[d] += 1
        if max(d) == 3: n3.append((m, G))
        print(m, g6(u, 11), g6(v, 11), 'diametros', d, 'conectividade', [nx.node_connectivity(g) for g in G])
print('pares por diametros', dict(c))
for m, G in n3[:1]:
    P = [[Counter(K_chegada(11, [e for e in g.edges if e not in q]) for q in combinations(g.edges, r)) for r in range(3)] for g in G]
    assert P[0][:2] == P[1][:2] and P[0][2] != P[1][2]; print('exato em fracoes, diametro 3: m', m, [sorted(g.edges) for g in G], 'K', *P[0][0], 'excesso', sum((P[0][2]-P[1][2]).values()))
