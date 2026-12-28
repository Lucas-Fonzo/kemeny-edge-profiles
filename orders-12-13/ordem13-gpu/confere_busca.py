"""Situacao da busca completa: faixas prontas, consistencia, empates em D1 e comparacao com as faixas que a CPU fez. Uso: python confere_busca.py"""
import json; from pathlib import Path
from busca_gpu import codigo
le = lambda d: [json.loads(f.read_text()) for f in Path(d).glob('m*.json')]
R, C = {}, {}
for r in le('resultados'): R.setdefault(r['m'], []).append(r)
for r in le('../ordem13/resultados13'): C.setdefault(r['m'], []).append(r)
ok = []; tot = emp = 0; cpu = []; h = codigo()
for m, L in sorted(R.items()):
    assert all(r['codigo'] == h and not r['compat'] and r['passadas'] == L[0]['passadas'] and (r['gerados'], r['soma']) == (L[0]['gerados'], L[0]['soma']) for r in L), m; emp += sum(len(r['empates_D1']) for r in L)
    if len(L) < L[0]['passadas']: continue
    assert sorted(r['passada'] for r in L) == list(range(len(L))) and sum(r['registros'] for r in L) == L[0]['gerados'], m; d = sum(r['distintos'] for r in L); ok.append(m); tot += d
    if m in C and len(C[m]) == C[m][0]['passadas']: assert d == sum(r['distintos'] for r in C[m]), ('difere da CPU', m); cpu.append(m)
falta = [m for m in range(20, 79) if m not in ok]
print(f'{len(ok)} de 59 faixas prontas, {tot} grafos distintos, registros de empate em D1: {emp}; {sum(r["t_total"] for L in R.values() for r in L)/3600:.2f} h de GPU'); print('iguais a CPU nas faixas', cpu); print('faltam', falta if falta else 'nenhuma: BUSCA COMPLETA')
