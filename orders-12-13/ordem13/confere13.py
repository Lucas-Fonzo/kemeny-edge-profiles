"""Situacao da ordem 13 resistente e, se houver empate em D1, confirmacao em fracoes exatas com comparacao de D2.
Nao ha total publicado para esta contagem; a referencia e a estimativa por sorteio, 1,33e11 (erro de cerca de 1%)."""
import json, sys
from pathlib import Path
from itertools import combinations
from collections import defaultdict
sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'ordem12'))
R = defaultdict(list)
for f in Path(sys.argv[1]).glob('m*_*de*.json'): r = json.loads(f.read_text()); R[r['m']].append(r)
ok = {m: L for m, L in R.items() if len(L) == L[0]['passadas']}; assert len({r['codigo'] for L in ok.values() for r in L}) <= 1
for L in ok.values(): assert len({r['gerados'] for r in L}) == 1 and sum(r['registros'] for r in L) == L[0]['gerados'] and all(r['n'] == 13 for r in L)
# grau minimo de um grafo resistente e 3 e ha 78 pares; faixas abaixo de 30 sao rapidas e entram por completude
falta = [m for m in range(20, 79) if m not in ok]; tot = sum(r['distintos'] for L in ok.values() for r in L)
print('faixas prontas', len(ok), '| faltam', falta); print('grafos distintos %d (%.2f%% de 1,33e11 estimados)' % (tot, tot/1.33e9))
emp = [(m, e) for m, L in ok.items() for r in L for e in r['empates_D1']]; print('grafos nao isomorfos com empate em (m,K,D1):', len(emp))
if emp:
    import networkx as nx
    from exato12 import compara
    def grafo(x, r): return nx.Graph([(j, i) for i in range(11) for j in range(i) if x >> (i*(i-1)//2+j) & 1]+[(j, 11) for j in range(11) if r >> (12+j) & 1]+[(j, 12) for j in range(12) if r >> j & 1])
    g = defaultdict(list); [g[m, h].append(grafo(x, r)) for m, (h, x, r) in emp]
    for (m, _), L in g.items():
        for G, H in combinations(L, 2):
            assert not nx.is_isomorphic(G, H) and G.size() == H.size() == m; i, d = compara(G, H)
            print('m', m, [nx.to_graph6_bytes(z, nodes=range(13), header=False).decode().strip() for z in (G, H)], 'K e D1 exatos iguais:', i, 'D2 diferente:', d)
