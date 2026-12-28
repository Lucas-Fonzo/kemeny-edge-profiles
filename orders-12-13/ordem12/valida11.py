"""Ordem 11 completa pelo programa novo: contagens por faixa iguais ao catalogo e nenhum empate em D1."""
import json, sys, numpy as np
from pathlib import Path
lv = np.loadtxt('../levels11.csv', delimiter=',', dtype=np.int64); t = np.zeros(5, np.int64)
for m in range(10, 55):
    r = json.loads((Path(sys.argv[1])/f'm{m}_0de1.json').read_text())
    assert r['distintos'] == lv[m, 2:].sum() and not r['empates_D1'], (m, r['distintos'], lv[m]); t += [r['distintos'], r['repetidos'], r['candidatos'], r['empates_K'], len(r['empates_D1'])]
print('PASS distintos, repetidos, candidatos, empates K (com repetidos), empates D1:', *t); assert t[0] == 369315249
