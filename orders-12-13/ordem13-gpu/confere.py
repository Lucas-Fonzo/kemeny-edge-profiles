"""Confere os resultados de busca_gpu.py contra os da CPU. Uso: python confere.py 11|12|13 PASTA
11: levels11.csv, total 2.561.499 e nenhum empate em D1. 12: ordem13/resist12. 13: faixas ja prontas em ordem13/resultados13.
No modo compativel (COMPAT=1) todas as contagens precisam ser iguais; no modo correto, os grafos distintos e os empates em D1."""
import json, sys, csv
from pathlib import Path
R = Path(__file__).resolve().parent.parent; n, d = int(sys.argv[1]), Path(sys.argv[2])
def le(m):
    L = [json.loads(f.read_text()) for f in d.glob(f'm{m}_*de*.json')]; assert L and len(L) == L[0]['passadas'] and len({(r['gerados'], r['soma'], r['codigo'], r['compat']) for r in L}) == 1 and sum(r['registros'] for r in L) == L[0]['gerados'], m
    return {**{k: sum(r[k] for r in L) for k in ('registros', 'empates_K', 'repetidos', 'distintos')}, 'emp': sum(len(r['empates_D1']) for r in L), 'compat': L[0]['compat'], 'np': len(L), 'var': max(r['varreduras'] for r in L)}
ref = {}
if n == 11: ref = {int(l[0]): {'distintos': int(l[3])} for l in csv.reader(open(R/'levels11.csv')) if l and l[0].isdigit() and 10 <= int(l[0]) <= 54}
if n == 12: ref = {int(f.stem[1:]): (lambda r: {'registros': r['gerados'], **{k: r[k] for k in ('empates_K', 'repetidos', 'distintos')}, 'emp': len(r['empates_D1'])})(json.loads(f.read_text())) for f in (R/'ordem13/resist12').glob('m*.json')}
if n == 13:
    P = {}
    for f in (R/'ordem13/resultados13').glob('m*_*de*.json'): r = json.loads(f.read_text()); P.setdefault(r['m'], []).append(r)
    ref = {m: {**{k: sum(r[k] for r in L) for k in ('registros', 'empates_K', 'repetidos', 'distintos')}, 'emp': sum(len(r['empates_D1']) for r in L)} for m, L in P.items() if len(L) == L[0]['passadas']}
ms = sorted({int(f.stem.split('_')[0][1:]) for f in d.glob('m*_*de*.json')}); tot = 0; assert n == 13 or set(ms) == set(ref), ('faixas', sorted(set(ms) ^ set(ref)))
for m in ms:
    if m not in ref: print('sem referencia:', m); continue
    g = le(m); tot += g['distintos']; c = [k for k in ref[m] if g['compat'] or k in ('distintos', 'emp')]; assert all(g[k] == ref[m][k] for k in c), (m, g, ref[m]); assert g['emp'] == 0
if n == 11: assert tot == 2561499
print(f"PASS ordem {n}, modo {'compativel' if g['compat'] else 'correto'}: {len(ms)} faixas, {tot} grafos distintos, 0 empates em D1; colunas iguais: {c}; ate {max(le(m)['np'] for m in ms)} passadas e {max(le(m)['var'] for m in ms)} varreduras")
