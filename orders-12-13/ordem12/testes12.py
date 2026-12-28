"""Pecas contra aritmetica exata e contra forca bruta."""
from nucleo12 import *
import random, sympy as sp
from fractions import Fraction as Q
from itertools import combinations
import networkx as nx
from exato12 import Kq, compara
assert P == sp.prevprime(2**49) and 13**11 < P
R = random.Random(12)
for _ in range(200000):
    a, b = R.randrange(P), R.randrange(P); assert mul(a, b) == a*b % P
for a in (0, 1, P-1, P-2):
    for b in (0, 1, P-1, P-2): assert mul(a, b) == a*b % P
assert all(inv(a)*a % P == 1 for a in [R.randrange(1, P) for _ in range(2000)])
def mk(G, k):
    x = sum(1 << (max(e)*(max(e)-1)//2+min(e)) for e in G.edges if max(e) < k); return x, sum(1 << v for v in G[k])
n = 12; k = 11; SB = subconjuntos(k); W = np.zeros((2, 512, 2, k, k+1), np.int64); feitos = nf = 0
for q in (.25, .5, .7, .9, 1):
    for _ in range(12):
        G = nx.gnp_random_graph(n, q, seed=R.randrange(10**9))
        x, S = mk(G, k); v = int(Ks(np.array([x]), np.array([S]), k)[0])
        if not nx.is_connected(G): assert v == -1; continue
        z = Kq(G); assert v == z.numerator*pow(z.denominator, -1, P) % P; feitos += 1
        # kfilhos contra kgeral, todos os S de um tamanho que deixem o filho conexo
        a = np.zeros(k, np.int64); linhas(x, k, a); d = np.array([bin(t).count('1') for t in a]); sz = R.randrange(3, 10)
        L = np.array([s for s in SB[sz] if all(s >> min(c) & 1 or any(s >> u & 1 for u in c) for c in nx.connected_components(G.subgraph(range(k))))])
        if len(L):
            m = bin(x).count('1')+sz; o = np.empty(len(L), np.int64); kfilhos(a, d, k, m, L, len(L), inv(2*m), W, o)
            assert np.array_equal(o, Ks(np.full(len(L), x), L, k)); nf += len(L)
print('K exato em n=12:', feitos, 'grafos (inclui K12); lote = individual:', nf, 'filhos')
# geracao completa por forca bruta: atlas de ordem 6 -> 7
from collections import Counter
at = [g for g in nx.graph_atlas_g()]; k = 6; SB = subconjuntos(k); alvo = {i for i, g in enumerate(at) if len(g) == 7 and g.size() < 21 and nx.is_connected(g) and nx.diameter(g) == 2}
porm = {}
for i in alvo: porm.setdefault(at[i].size(), []).append(i)
visto = Counter(); A = [np.zeros(8, np.int64) for _ in range(6)]; G_ = np.zeros((64, 8), np.int64); L = np.zeros(64, np.int64)
for g in at:
    if len(g) != 6: continue
    x = sum(1 << (max(e)*(max(e)-1)//2+min(e)) for e in g.edges)
    for sz in range(1, 7):
        c = aceitos(x, 6, SB[sz], sz, A[0], A[1], A[2], A[3], G_, A[4], A[5], L)
        for S in L[:c]:
            h = g.copy(); h.add_edges_from((6, v) for v in range(6) if S >> v & 1)
            if h.size() == 21: continue
            r = [i for i in porm.get(h.size(), []) if nx.faster_could_be_isomorphic(at[i], h) and nx.is_isomorphic(at[i], h)]; assert len(r) == 1; visto[r[0]] += 1
assert set(visto) == alvo; print('ordem 7: todos os', len(alvo), 'grafos de diametro dois gerados; repeticoes:', sum(visto.values())-len(alvo))
# controle em n=12: par de Whitney (t=2) reconhecido pelo filtro de D1 e confirmado em fracoes
M0 = [(0,4),(0,6),(0,9),(2,6),(2,8),(4,8),(4,9)]; cop = [tuple(x if x > 7 else x+1 for x in e) for e in M0]; Pz = [(x, 10+i) for i in range(2) for x in (8, 9)]; sw = {8: 9, 9: 8}
par = [nx.Graph(M0+c+Pz) for c in (cop, [tuple(sw.get(x, x) for x in e) for e in cop])]; X, S = map(np.array, zip(*[mk(g, 11) for g in par]))
assert len(set(Ks(X, S, 11))) == 1 == len(set(D1(X, S, 11))) and novos(X, S, np.array([0, 2]), 11).tolist() == [1, 1] and compara(*par) == (True, True)
h = nx.relabel_nodes(par[0], dict(zip(range(12), R.sample(range(12), 12)))); a, b = zip(mk(par[0], 11), mk(h, 11)); assert novos(np.array(a), np.array(b), np.array([0, 2]), 11).tolist() == [1, 0]
print('par de Whitney em n=12: empate mantido, copia isomorfa descartada, D2 distinto confirmado')
