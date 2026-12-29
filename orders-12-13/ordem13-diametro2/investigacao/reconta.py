"""Reconta, com a folga nova (4e-5), as passadas da ordem 13 feitas com a folga antiga (1e-5): contagem e soma das chaves dos grafos proprios tem de ser iguais as gravadas. Sem filtros. Uso: python reconta.py AVOS PASTA"""
from motor4 import *
s = Motor(13, sys.argv[1]); D = Path(sys.argv[2]); saida = Path('reconta.json'); R = json.loads(saida.read_text()) if saida.exists() else {}
for m in (33, 36, 41):
    s.regra(m)
    for f in sorted(D.glob(f'm{m}_*de*.json')):
        a = json.loads(f.read_text())
        if a['codigo'] != '325337b73f40253c' or f.stem in R: continue
        t = time.time(); n = k = 0; K = a['K']; np_ = a['passadas']*(len(K)-1)
        for lo, hi in zip(K, K[1:]): s.prepara(m, lo, hi, 1/np_); r = s.varre(m, lambda *x: [], 0, None); n += r[4]; k = (k+r[5]) % 2**64
        R[f.stem] = dict(gravado=a['candidatos'], recontado=n, dif=n-a['candidatos'], soma_igual=k == a['soma'], dif_soma=(k-a['soma']) % 2**64, codigo=a['codigo']); saida.write_text(json.dumps(R)); print(f.stem, R[f.stem], f'{time.time()-t:.0f} s', flush=True)
print('passadas', len(R), 'com diferenca', sum(not v['soma_igual'] for v in R.values()), 'grafos', sum(v['dif'] for v in R.values()))
