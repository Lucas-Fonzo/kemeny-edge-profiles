"""Confere a busca da ordem 13 a partir dos resultados gravados, sem placa e sem catalogo, e regrava ../order13.csv.
Cobertura das fatias de K; codigo de cada passada entre as versoes incluidas; igualdade entre a placa alugada e a local."""
import csv, glob, hashlib, json, sys
from collections import defaultdict
from pathlib import Path
A = Path(__file__).resolve().parent; F = ('motor4.py', 'gpu.py', 'nucleo4.cu')
cod = lambda d: hashlib.sha256(b''.join((d/f).read_bytes().replace(b'\r\n', b'\n') for f in F)).hexdigest()[:16]
V = {cod(d): d.name for d in (A, *sorted((A/'versoes').iterdir()))}; FORA = 'ae1f2d601bcbe580'      # primeira versao usada na nuvem, nao guardada; so fez a faixa 33, refeita com a versao final
def le(p):
    R = defaultdict(list); S = {}
    for f in p.glob('m*_*de*.json'): r = json.loads(f.read_text()); R[r['m']].append(r)
    for m, L in R.items():
        L.sort(key=lambda r: r['passada']); K = [r['K'] for r in L]; n = L[0]['passadas']
        assert [r['passada'] for r in L] == list(range(n)) and all(r['n'] == 13 and r['nivel'] == 1 and r['passadas'] == n and not r['empates_D1'] for r in L), m
        assert K[0][0] < 144/13 and K[-1][-1] == 40 and all(a[-1] == b[0] for a, b in zip(K, K[1:])), ('fatias nao cobrem K', m)
        assert all(r['codigo'] in V or (r['codigo'] == FORA and m == 33) for r in L), ('versao desconhecida', m)
        S[m] = [sum(r[k] for r in L) for k in ('distintos', 'empates_K', 'repetidos', 'candidatos')]+[sum(r['soma'] for r in L) % 2**64]
    return S
N, P = le(A/'resultados_nuvem'), le(A/'resultados_local'); assert sorted(N) == list(range(12, 79)) and N[78][0] == 1
for m in P: assert (P[m][0], *P[m][2:]) == (N[m][0], *N[m][2:]), ('placas diferem', m)
del N[78]; T = sum(v[0] for v in N.values())      # sem o K13, de diametro 1
with open(A.parent/'order13.csv', 'w', newline='') as f:
    w = csv.writer(f, lineterminator='\n'); w.writerow('edges,distinct_graphs,records_with_repeated_K,isomorphic_copies_removed,ties_in_D1,distinct_graphs_second_gpu'.split(','))
    for m, v in sorted(N.items()): w.writerow([m, *v[:3], 0, P[m][0] if m in P else ''])
print('PASS:', T, 'grafos de ordem 13 e diametro 2, nenhum empate em D1;', len(P), 'de 67 faixas iguais nas duas placas; so na nuvem:', sorted(set(range(12, 79))-set(P)), f'({1-sum(P[m][0] for m in P if m < 78)/T:.1%} dos grafos)')
