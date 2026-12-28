"""Refaz passadas ja gravadas e exige resultado identico (tudo menos os tempos). Uso: python refaz.py CAT11 m:passada ..."""
import sys; from busca_gpu import *
def le(a): m, p = a.split(':'); f, = Path('resultados').glob(f'm{m}_{p}de*.json'); return json.loads(f.read_text())
s = Motor(13, sys.argv[1], vram=min(le(a)['vram'] for a in sys.argv[2:])); ruim = 0
for a in sys.argv[2:]:
    x = le(a); r = json.loads(json.dumps(s.passada(x['m'], x['passadas'], x['passada']))); fora = {'t_filtros', 't_empates', 't_total', 'vram'}
    if x['vram'] != r['vram']: fora |= {'guardados', 'varreduras'}                                    # falsos positivos dependem do tamanho do filtro
    d = [k for k in x if k not in fora and x[k] != r.get(k)]; ruim += bool(d)
    print(time.strftime('%H:%M:%S'), 'DIFERENTE' if d else 'IDENTICA', f'm={x["m"]} passada {x["passada"]}', d, f"{r['registros']} grafos, {r['empates_K']} empates em K, {len(r['empates_D1'])} em D1, {r['t_total']/60:.1f} min", flush=True)
print('REFEITAS: ' + ('FALHA' if ruim else 'todas identicas')); sys.exit(ruim > 0)
