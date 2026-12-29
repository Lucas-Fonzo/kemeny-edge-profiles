"""Ordem 13: um par sem aresta e sem vizinho comum exige 1+11 = 12 arestas ausentes. Logo, com 67 arestas ou mais, todo grafo tem diametro <= 2,
e a contagem tem de ser a de todos os grafos com 78-m arestas (formula de Burnside), sem usar o motor nem o catalogo."""
import json, glob, math
from fractions import Fraction; from collections import Counter
N, M = 13, 78; T = [Fraction(0)]*(M+1)
def part(n, k):
    if n == 0: yield []; return
    for a in range(min(n, k), 0, -1):
        for r in part(n-a, a): yield [a]+r
for p in part(N, N):
    z = math.prod(k**c*math.factorial(c) for k, c in Counter(p).items()); cic = []
    for i, a in enumerate(p):
        cic += [a]*((a-1)//2)+([a//2] if a % 2 == 0 else [])
        for b in p[i+1:]: cic += [math.lcm(a, b)]*math.gcd(a, b)
    q = [1]+[0]*M
    for c in cic:
        for e in range(M, c-1, -1): q[e] += q[e-c]
    for e in range(M+1): T[e] += Fraction(q[e], z)
assert sum(T) == 50502031367952, sum(T)      # OEIS A000088(13)
G = Counter()
for f in glob.glob('resultados_nuvem/m*_*de*.json'): r = json.load(open(f)); G[r['m']] += r['distintos']
assert all(G[m] <= T[m] for m in range(12, 79))
for m in range(64, 79): print(m, G[m], T[m], G[m] == T[m])
assert all(G[m] == T[m] for m in range(67, 79)) and G[66] < T[66]; print('PASS: 67 a 78 iguais a Burnside')
