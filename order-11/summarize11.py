from pathlib import Path
import csv, json, sys, math
from collections import Counter
from itertools import combinations

import networkx as nx
from stress import K
if not __debug__:raise RuntimeError('Assertions required')
from finish11 import load,digest,part
dir=Path('finish11')
cache=json.loads((dir/'cache.json').read_text())
counts=cache['counts']
table=[list(map(int,line.split(','))) for line in Path('levels11.csv').read_text().splitlines()[1:]]
assert counts==[r[2:] for r in table] and len(table)==56
assert sum(sum(r[1:]) for r in table)==1018997864
def verify(code):
    g=nx.from_graph6_bytes(code.encode())
    assert len(g)==11 and nx.diameter(g)==2
    e=list(g.edges)
    def values(j):
        return Counter(K(11,[x for x in e if x not in pair]) for pair in combinations(e,j))
    return [values(j) for j in range(3)]
rows=[]
for m,(weak,strong) in enumerate(counts):
    if not weak+strong:continue
    source=digest(part(m))
    assert source==cache['parts'][str(m)]
    r=load(m,source,weak+strong)
    assert r['n']==weak+strong and r['m']==m and 0<=r['exact']<=r['screen']<=r['n']
    assert r['pairs']==sum(math.comb(len(g),2) for g in r['ties'])
    wins=0
    for group in r['ties']:
        vals=[verify(c) for c in group]
        for x,y in combinations(vals,2):
            assert x[:2]==y[:2]
            wins+=int(x[2]!=y[2])
    assert r['wins']==wins
    rows.append([m,r['n'],strong,r['screen'],r['exact'],len(r['ties']),r['pairs'],wins,round(r['K']+r['sort']+r['rest'],4)])
assert len(rows)==45
totals=[sum(column) for column in list(zip(*rows))[1:]]
assert totals[:2]==[369315249,2561499]
with open('summary11.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow(['edges','diameter_two','robust_subset','fingerprint_candidates','exact_m_K_candidates','D1_tied_groups','D1_tied_pairs','D2_separations','seconds']);w.writerows(rows)
print('diameter two, robust subset, screen, exact, groups, pairs, wins, time',totals)
