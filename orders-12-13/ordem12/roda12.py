"""Executa a ordem 12 faixa a faixa, com retomada. Uso: python roda12.py PAIS SAIDA TMP [faixas]
Interromper e seguro: faixas prontas ficam em SAIDA; a faixa em andamento recomeca."""
import sys, shutil, json
from busca12 import *
EST = {24: .34e6, 28: .175e9, 30: 1.21e9, 33: 5.65e9, 35: 7.8e9, 36: 8.1e9, 37: 7.5e9, 39: 4.85e9, 40: 3.2e9, 44: .43e9}     # faixas prontas e amostras de 0,3% a 2%
def estima(m): return float(np.exp(np.interp(m, list(EST), np.log(list(EST.values())))))
def passadas(m): return 2 if 33 <= m <= 39 else 1
if __name__ == '__main__':
    pais, saida, tmp = map(Path, sys.argv[1:4]); ms = eval(sys.argv[4]) if len(sys.argv) > 4 else sorted(range(11, 66), key=lambda m: estima(m))
    saida.mkdir(exist_ok=True, parents=True); tmp.mkdir(exist_ok=True, parents=True); assert __debug__ and DIAM
    assert sum((pais/f'm{e}.bin').stat().st_size for e in range(56)) == 8*1018997864
    for m in ms:
        npas = passadas(m)
        for pas in range(npas):
            f = saida/f'm{m}_{pas}de{npas}.json'
            if f.exists(): r = json.loads(f.read_text()); assert r['codigo'] == codigo() and r['fracao'] == 1, f; continue
            precisa = 8*1.3*estima(m)/npas+8e9
            if shutil.disk_usage(tmp).free < precisa: raise SystemExit(f'm={m}: preciso de {precisa/1e9:.0f} GB livres')
            r = faixa(12, m, pais, tmp, npas, pas); r['fracao'] = 1.0; q = f.with_suffix('.tmp'); q.write_text(json.dumps(r)); q.replace(f)
            print(time.strftime('%d/%m %H:%M'), {k: v if k != 'empates_D1' else len(v) for k, v in r.items() if k in 'm passada distintos repetidos candidatos empates_K empates_D1 t_gera t_total'.split()}, flush=True)
