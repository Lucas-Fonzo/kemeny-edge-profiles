"""Confirma cada par separador com fracoes exatas (K, D1 e D2) e classifica. Uso: python confirma.py ORDEM PASTA -> PASTA/separadores.csv"""
import sys, json, csv, networkx as nx
from itertools import combinations
from collections import Counter
from multiprocessing import Pool
from d2 import exato, tira, g6
def perfil(e, n):
    m = len(e); chave = lambda v: (v is None, v or 0)
    return exato(e, n), sorted((exato(tira(e, i), n) for i in range(m)), key=chave), sorted((exato(tira(e, i, j), n) for i, j in combinations(range(m), 2)), key=chave)
def torce(a, b):
    """b e uma unica torcao de Whitney de a? Separa a num par de vertices {u,v} e troca u com v em alguns dos pedacos."""
    G = nx.Graph(a); B = nx.Graph(b)
    for u, v in combinations(G, 2):
        H = G.copy(); H.remove_nodes_from((u, v)); cs = [set(c) for c in nx.connected_components(H)]
        if len(cs) < 2: continue
        for k in range(1, 1 << len(cs)-1):
            lado = set().union(*(c for i, c in enumerate(cs) if k >> i & 1)); t = {u: v, v: u}
            T = nx.Graph([(t.get(x, x), t.get(y, y)) if x in lado or y in lado else (x, y) for x, y in G.edges])
            if nx.is_isomorphic(T, B): return True
    return False
def par(z):
    n, m, a, b, da, db = z; a, b = [[tuple(x) for x in e] for e in (a, b)]; A, B = perfil(a, n), perfil(b, n); G = [nx.Graph(e) for e in (a, b)]
    assert len(a) == len(b) == m and A[:2] == B[:2] and A[2] != B[2] and not nx.is_isomorphic(*G) and all(len(g) == n for g in G)
    des = [p[2].count(None) for p in (A, B)]; assert des == [da, db]
    return [m, g6(a, n), g6(b, n), A[0], *map(nx.diameter, G), *map(nx.node_connectivity, G), *map(nx.edge_connectivity, G), *(min(d for _, d in g.degree) for g in G), sorted(dict(G[0].degree).values()) == sorted(dict(G[1].degree).values()), sum((Counter(A[2])-Counter(B[2])).values()), *des, torce(a, b)]
if __name__ == '__main__':
    n, pasta = int(sys.argv[1]), sys.argv[2]; S = json.load(open(f'{pasta}/separadores.json'))
    with Pool(int(__import__("os").environ.get("PROC", 4))) as p: L = p.map(par, [(n, *s) for s in S], 1)
    L.sort(key=lambda l: l[:3])
    with open(f'{pasta}/separadores.csv', 'w', newline='\n', encoding='utf-8') as f:
        w = csv.writer(f, lineterminator='\n'); w.writerow('arestas,graph6_A,graph6_B,K,diametro_A,diametro_B,conectividade_A,conectividade_B,conect_arestas_A,conect_arestas_B,grau_min_A,grau_min_B,mesma_sequencia_de_graus,D2_em_A_fora_de_B,desconexoes_D2_A,desconexoes_D2_B,torcao_de_Whitney'.split(',')); w.writerows(L)
    c = lambda i: dict(sorted(Counter(tuple(sorted(l[i:i+2])) for l in L).items()))
    print('confirmados com fracoes exatas:', len(L)); print('por arestas', dict(sorted(Counter(l[0] for l in L).items()))); print('diametros', c(4)); print('conectividade de vertices', c(6)); print('conectividade de arestas', c(8)); print('grau minimo', c(10))
    print('mesma sequencia de graus', dict(Counter(l[12] for l in L)), '| uma torcao de Whitney', dict(Counter(l[16] for l in L)), '| mesmo numero de desconexoes em D2', dict(Counter(l[14] == l[15] for l in L))); print('pares que seguem conexos apos QUAISQUER duas remocoes:', sum(l[14] == l[15] == 0 for l in L))
