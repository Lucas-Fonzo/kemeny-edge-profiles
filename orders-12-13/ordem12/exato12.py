"""K em fracoes exatas (inversa racional) e comparacao exata de D1 e D2."""
from fractions import Fraction as Q
from itertools import combinations
from collections import Counter
import sympy as sp, networkx as nx
def Kq(G):
    """K exato por resistencias: inversa racional da laplaciana aterrada em outro vertice (0)."""
    n = len(G); E = [i for i in range(1, n)]
    M = sp.Matrix(n-1, n-1, lambda i, j: G.degree(E[i]) if i == j else -int(G.has_edge(E[i], E[j])))
    X = sp.polys.matrices.DomainMatrix.from_Matrix(M).to_field().inv().to_Matrix(); b = sp.Matrix([G.degree(v) for v in E])
    r = sum(b[i]*X[i, i] for i in range(n-1))-(b.T*X*b)[0]/(2*G.size()); return Q(int(r.p), int(r.q))
def perfil(G, r):
    c = Counter()
    for corte in combinations(list(G.edges), r):
        H = G.copy(); H.remove_edges_from(corte); c[Kq(H) if nx.is_connected(H) else None] += 1
    return c
def compara(G, H):
    """(K e D1 iguais, D2 diferentes)"""
    return perfil(G, 0) == perfil(H, 0) and perfil(G, 1) == perfil(H, 1), perfil(G, 2) != perfil(H, 2)
