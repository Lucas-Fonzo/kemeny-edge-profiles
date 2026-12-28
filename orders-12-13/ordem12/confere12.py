"""Situacao e conferencia final da ordem 12. Total esperado de grafos de diametro dois: OEIS A241706, a(12)."""
import json, sys
from pathlib import Path
from itertools import combinations
from collections import Counter, defaultdict
A = 64093257951; R = defaultdict(list)
for f in Path(sys.argv[1]).glob('m*de*.json'): r = json.loads(f.read_text()); R[r['m']].append(r)
ok = {m: L for m, L in R.items() if len(L) == L[0]['passadas']}; assert len({r['codigo'] for L in ok.values() for r in L}) <= 1
for L in ok.values(): assert len({r['gerados'] for r in L}) == 1 and sum(r['registros'] for r in L) == L[0]['gerados'] and all(r['fracao'] == 1 and r['n'] == 12 and r['diametro_dois'] for r in L)
tot = sum(r['distintos'] for L in ok.values() for r in L); emp = [(m, e) for m, L in ok.items() for r in L for e in r['empates_D1']]
falta = [m for m in range(11, 66) if m not in ok]
print('faixas prontas', len(ok), 'de 55; faltam', falta); print(f'grafos distintos {tot} de {A} ({100*tot/A:.2f}%)'); print('grafos nao isomorfos com empate em (m,K,D1):', len(emp))
if emp:      # confirma em fracoes e compara D2
    import networkx as nx
    from exato12 import compara
    def grafo(x, S): return nx.Graph([(j, i) for i in range(11) for j in range(i) if x >> (i*(i-1)//2+j) & 1]+[(j, 11) for j in range(11) if S >> j & 1])
    g = defaultdict(list); [g[m, h].append(grafo(x, S)) for m, (h, x, S) in emp]
    for (m, _), L in g.items():
        for G, H in combinations(L, 2):
            assert not nx.is_isomorphic(G, H)
            igual, dif = compara(G, H); print('m', m, [nx.to_graph6_bytes(z, nodes=range(12), header=False).decode().strip() for z in (G, H)], 'K e D1 exatos iguais:', igual, 'D2 diferente:', dif)
if not falta: print('TOTAL CONFERE COM O OEIS' if tot == A else 'TOTAL DIFERE DO OEIS: investigar')
