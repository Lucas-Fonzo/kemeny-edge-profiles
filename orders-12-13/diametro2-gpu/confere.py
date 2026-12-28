"""Confere resultados de diametro 2 contra as referencias. Uso: python confere.py 10|11|12|13 PASTA [parcial]
10: OEIS A241706 (total). 11: levels11.csv, faixa a faixa. 12: ordem12/resultados, faixa a faixa (total do OEIS). O grafo completo tem diametro 1 e e descontado."""
import json, sys, csv; from pathlib import Path
R = Path(__file__).resolve().parent.parent; n, d = int(sys.argv[1]), Path(sys.argv[2]); E = n*(n-1)//2; G, ref = {}, {}
for f in d.glob('m*_*de*.json'): r = json.loads(f.read_text()); G.setdefault(r['m'], []).append(r)
if n == 11: ref = {int(l[0]): int(l[2])+int(l[3]) for l in csv.reader(open(R/'levels11.csv')) if l and l[0].isdigit()}
if n == 12:
    for f in (R/'ordem12/resultados').glob('m*_*.json'): r = json.loads(f.read_text()); ref[r['m']] = ref.get(r['m'], 0)+r['distintos']
total = {10: 4116896, 11: 369315249, 12: 64093257951}.get(n); T = emp = 0; bate = []
for m, L in sorted(G.items()):
    assert sorted(r['passada'] for r in L) == list(range(L[0]['passadas'])) and len({(r['gerados'], r['soma'], r['codigo'], r['nivel'], r['passadas']) for r in L}) == 1 and sum(r['registros'] for r in L) == L[0]['gerados'] and L[0]['nivel'] == 1, ('incompleta ou incoerente', m)
    t = sum(r['distintos'] for r in L); assert m < E or t == 1; t -= m == E; T += t; emp += sum(len(r['empates_D1']) for r in L)
    if ref: assert t == ref.get(m, 0), ('faixa difere', m, t, ref.get(m)); bate.append(m)
if 'parcial' not in sys.argv: assert set(range(n-1, E+1)) <= set(G), 'faltam faixas'; assert total in (None, T), (T, total)
print(f"PASS ordem {n}: {len(G)} faixas, {T} grafos de diametro 2, {emp} registros de empate em D1; {len(bate)} faixas iguais a referencia{'' if 'parcial' in sys.argv or not total else '; total igual ao conhecido'}; {sum(r['t_total'] for L in G.values() for r in L)/60:.1f} min de GPU")
