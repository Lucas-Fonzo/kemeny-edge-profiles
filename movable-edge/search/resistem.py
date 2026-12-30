"""Os pares que seguem conexos apos quaisquer duas remocoes, por outro caminho: networkx (conectividade de arestas >= 3) e K em ponto flutuante (tempos medios de chegada)."""
import json, csv, numpy as np, networkx as nx
from collections import Counter
from itertools import combinations
from d2 import g6
def K(A):
    d = A.sum(1); w = np.linalg.eigvalsh(A/np.sqrt(np.outer(d, d)))[:-1]; return float((1/(1-w)).sum())
def perfil(e, n, k):
    r = []
    for z in combinations(e, k):
        A = np.zeros((n, n))
        for i, j in set(e)-set(z): A[i, j] = A[j, i] = 1
        r.append(K(A))
    return np.sort(r)
S = [s for s in json.load(open('resultados12/separadores.json')) if s[3] == s[4] == 0]; L = []
for m, a, b, _, _ in S:
    a, b = [[tuple(x) for x in e] for e in (a, b)]; G = [nx.Graph(e) for e in (a, b)]; assert all(nx.edge_connectivity(g) >= 3 and len(g) == 12 for g in G) and not nx.is_isomorphic(*G)
    d = [np.abs(perfil(a, 12, k)-perfil(b, 12, k)).max() for k in (0, 1, 2)]; assert d[0] < 1e-9 and d[1] < 1e-9 and d[2] > 1e-7, d
    L.append([m, g6(a, 12), g6(b, 12), K(nx.to_numpy_array(G[0])), *map(nx.diameter, G), *map(nx.node_connectivity, G), *map(nx.edge_connectivity, G), *(min(x for _, x in g.degree) for g in G), d[2]])
with open('resultados12/resistem_a_duas_remocoes.csv', 'w', newline='\n') as f: w = csv.writer(f, lineterminator='\n'); w.writerow('arestas,graph6_A,graph6_B,K,diametro_A,diametro_B,conectividade_A,conectividade_B,conect_arestas_A,conect_arestas_B,grau_min_A,grau_min_B,maior_diferenca_em_D2'.split(',')); w.writerows(L)
print(len(L), 'pares confirmados'); 
for t, i in (('arestas', 0), ('diametros', slice(4, 6)), ('conectividade', slice(6, 8)), ('conect. arestas', slice(8, 10)), ('grau minimo', slice(10, 12))): print(t, dict(sorted(Counter(l[i] if isinstance(i, int) else tuple(sorted(l[i])) for l in L).items())))
print('menor diferenca em D2', min(l[12] for l in L)); print(*(l[:3] for l in L[:3]), sep='\n')
