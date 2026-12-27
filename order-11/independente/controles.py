"""Ordens 6 a 10: reproduz a busca geral (com os dois pares conhecidos) e mede injetividade em diametro dois."""
from busca import *
import gzip, time, networkx as nx
def carrega(n):
    if n <= 7:
        L = [nx.to_graph6_bytes(g, header=False) for g in nx.graph_atlas_g() if len(g) == n and nx.is_connected(g)]; raw = b''.join(L)
    else: raw = (gzip.open('../graph10c.g6.gz') if n == 10 else open(f'../graph{n}c.g6', 'rb')).read()
    w = 2+(n*(n-1)//2+5)//6; a = np.frombuffer(raw.replace(b'\r', b''), np.uint8).reshape(-1, w)
    xs = np.zeros(len(a), np.int64)
    for k in range(n*(n-1)//2): xs |= ((a[:, 1+k//6].astype(np.int64)-63) >> (5-k % 6) & 1) << k
    return xs
if __name__ == '__main__':
    for n in range(6, 11):
        t = time.time(); xs = carrega(n); m = np.zeros(len(xs), np.int64)
        for k in range(n*(n-1)//2): m += xs >> k & 1
        c = classes(xs, n); full = n*(n-1)//2
        for nome, sel in [('conexos', c >= 0), ('diametro 2', (c > 0) & (m < full))]:
            tot = np.zeros(3, np.int64); pares = 0; sep = []
            for e in np.unique(m[sel]):
                a, b, gr = busca(xs[sel & (m == e)], n, int(e)); p, s = separacoes(gr, n)
                tot += [a, b, len(gr)]; pares += p; sep += s
            print(n, nome, int(sel.sum()), 'triados/empates K/grupos D1', *tot, 'pares', pares, 'separacoes', [(g6(a, n), g6(b, n)) for a, b in sep], round(time.time()-t, 1), 's', flush=True)
