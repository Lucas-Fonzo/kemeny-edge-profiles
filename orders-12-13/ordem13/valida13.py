"""Confere o motor em disco: ordem 11 completa (resultado conhecido) e faixas da ordem 12 contra proto13.py."""
import json, sys, numpy as np
from pathlib import Path
def le(d, m): L = [json.loads(f.read_text()) for f in Path(d).glob(f'm{m}_*de*.json')]; assert L and len(L) == L[0]['passadas'] and len({r['gerados'] for r in L}) == 1 and sum(r['registros'] for r in L) == L[0]['gerados'], m; return L
s = lambda L, k: sum(r[k] for r in L)
if sys.argv[1] == '11':
    lv = np.loadtxt('../levels11.csv', delimiter=',', dtype=np.int64); t = 0
    for m in range(10, 55): L = le(sys.argv[2], m); assert s(L, 'distintos') == lv[m, 3], (m, s(L, 'distintos'), lv[m]); assert not any(r['empates_D1'] for r in L); t += s(L, 'distintos')
    print('PASS ordem 11:', t, 'grafos, iguais em cada faixa'); assert t == 2561499
else:
    ms = sorted({int(f.stem.split('_')[0][1:]) for f in Path(sys.argv[2]).glob('m*_*.json')})
    for m in ms:
        L = le(sys.argv[2], m); r = json.loads(Path(f'resist12/m{m}.json').read_text()); assert [s(L, k) for k in ('registros', 'empates_K', 'repetidos', 'distintos')] == [r[k] for k in ('gerados', 'empates_K', 'repetidos', 'distintos')], m
    print('PASS ordem 12, faixas', ms)
