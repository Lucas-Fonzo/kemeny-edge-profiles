"""Falta de espaco no fechamento: a fatia tem de ir em duas e dar o mesmo total. Uso: python testa_divide.py AVOS11"""
from motor4 import *
s=Motor(11,sys.argv[1],vram=5e8); g0=Motor.fecha; n=[0]
def fecha(s_,ox,os_,ns,ini,res,emp):
    n[0]+=1
    if n[0]<=2: ox.zera(min(ns,1000)); raise SemEspaco('simulado')      # estraga a lista de proposito: a fatia tem de ser refeita do zero
    return g0(s_,ox,os_,ns,ini,res,emp)
Motor.fecha=fecha
for m in (27,33):
    n[0]=9; l=s.plano(m); a=s.passada(m,1,0,[l[0][0],l[-1][-1]]); n[0]=0; b=s.passada(m,1,0,[l[0][0],l[-1][-1]]); print(m,a['distintos'],b['distintos'],'fechamentos',n[0]); assert a['distintos']==b['distintos'] and b['dividida'] and b['K']==a['K'] and b['empates_K']>=a['empates_K']
print('PASS')
