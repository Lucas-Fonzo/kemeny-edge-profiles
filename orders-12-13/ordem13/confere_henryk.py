"""Recontagem das classes de ordem 12 enviadas por Henryk Sobon (ponte; resistentes de grau minimo 3 e 4), por numero de arestas.
Uso: python confere_henryk.py A10 [faixas]      (A10: saida de avos.py 10). Resistentes: dois vertices acrescentados a ordem 10. Ponte: contagem de Burnside."""
import sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'order-11'/'independente'))
from busca13 import *
from burnside_proprio import por_arestas
@njit
def filhos4(x, q, m1, m, iV, sA, pA, sB, pB, a, a2, d, d2, c, w, e, G, G2, img, L, L2, o, W, Kb, Rb):
    """Todos os descendentes aceitos do avo x com m arestas. Devolve a quantidade; -1 se nao couber em Kb."""
    linhas(x, q, a); R = exigidos(a, q, 2)
    if R < 0: return 0
    ng = -1; dm = 0; z = 0
    for v in range(q): d[v] = pop(a[v]); dm = max(dm, d[v])
    for s1 in range(max(2, dm), q+1):
        s2 = m-m1-s1
        if s2 < s1 or s2 > q+1: continue
        n1, ng = aceita(a, q, 2, R, sA[pA[s1]:pA[s1+1]], s1, d, c, w, G, img, e, L, ng)
        for u in range(n1):
            S1 = L[u]; poe(a, q, S1, a2); R2 = exigidos(a2, q+1, 3)
            if R2 < 0: continue
            for v in range(q+1): d2[v] = pop(a2[v])
            mi=99
            for v in range(q+1): mi=min(mi,d2[v])
            if mi>4: continue
            n2, _ = aceita(a2, q+1, 3, R2, sB[pB[s2]:pB[s2+1]], s2, d2, c, w, G2, img, e, L2, -1)
            z2=0
            for v in range(n2):
                mi=pop(L2[v])
                for j in range(q+1): mi=min(mi,d2[j]+((L2[v]>>j)&1))
                if mi<=4: L2[z2]=L2[v]; z2+=1
            n2=z2
            if not n2: continue
            if z+n2 > len(Kb): return -1
            kfilhos(a2, d2, q+1, m, L2, n2, iV, W, o)
            for v in range(n2): Kb[z] = o[v]; Rb[z] = (S1 << 12) | L2[v]; z += 1
    return z
@njit(parallel=True)
def colhe(xs,q,m1,m,sA,pA,sB,pB,BB,cap,K,X,R,D,cont,tot):
    iV=inv(2*m); mA=maior(pA); mB=maior(pB)
    for b in prange((len(xs)+BB-1)//BB):
        a=np.zeros(q+2,np.int64);a2=np.zeros(q+2,np.int64);d=np.zeros(q+2,np.int64);d2=np.zeros(q+2,np.int64);c=np.zeros(q+3,np.int64);w=np.zeros(q+3,np.int64);e=np.zeros(q+3,np.int64);img=np.zeros(q+3,np.int64)
        G=np.zeros((48,q),np.int64);G2=np.zeros((48,q+1),np.int64);L=np.empty(mA,np.int64);L2=np.empty(mB,np.int64);o=np.empty(mB,np.int64);W=np.empty((2,mB,2,q+1,q+2),np.int64);Kb=np.empty(MAXF,np.int64);Rb=np.empty(MAXF,np.int64)
        z=0;t=0;g=np.zeros(q+2,np.int64)
        for i in range(b*BB,min(len(xs),(b+1)*BB)):
            n=filhos4(xs[i],q,m1,m,iV,sA,pA,sB,pB,a,a2,d,d2,c,w,e,G,G2,img,L,L2,o,W,Kb,Rb)
            if n<0: t=-(1<<60);break
            t+=n; linhas(xs[i],q,a)
            for v in range(n):
                s1=Rb[v]>>12; s2=Rb[v]&4095
                for j in range(q): g[j]=pop(a[j])+((s1>>j)&1)+((s2>>j)&1)
                g[q]=pop(s1)+((s2>>q)&1); g[q+1]=pop(s2); mi=g[0]
                for j in range(1,q+2): mi=min(mi,g[j])
                if mi<=4:
                    if z<cap: K[b*cap+z]=Kb[v];X[b*cap+z]=xs[i];R[b*cap+z]=Rb[v];D[b*cap+z]=mi
                    z+=1
        cont[b]=z;tot[b]=t
def ming(x,q):
    d=np.zeros((q,len(x)),np.int8)
    for i in range(q):
        for j in range(i): t=((x>>(i*(i-1)//2+j))&1).astype(np.int8); d[i]+=t; d[j]+=t
    return d.min(0)
A=Path(sys.argv[1]); MS=eval(sys.argv[2]) if len(sys.argv)>2 else range(11,60); q=10; sA,pA=tabela(q); sB,pB=tabela(q+1); BB=128; NBL=128; cap=1<<16
H=np.loadtxt(AQUI/'henryk12.csv',delimiter=',',skiprows=1,dtype=np.int64); T0=time.time()
b=por_arestas(10); print('ponte = grafos de ordem 10 com m-11 arestas:',all(int(r[1])==(b[r[0]-11] if r[0]-11<=45 else 0) for r in H),'soma',H[:,1].sum(),flush=True)
B=[np.empty(NBL*cap,np.int64) for _ in range(4)]; bad=0; tt=np.zeros(3,np.int64)
for r in H:
    m=int(r[0])
    if m not in MS: continue
    acc=[[] for _ in range(4)]; ger=0; av=[0,0]; t1=time.time()
    for m1 in range(46):
        p=A/f'm{m1}.bin'
        if m-m1<4 or m-m1>2*q+1 or (m-m1)*q<4*m1 or not p.exists() or not p.stat().st_size: continue
        x=np.fromfile(p,np.int64); n0=len(x); x=x[ming(x,q)<=4]; av[0]+=n0; av[1]+=len(x)
        for i in range(0,len(x),BB*NBL):
            y=x[i:i+BB*NBL]; nb=-(-len(y)//BB); c=np.zeros(nb,np.int64); t=np.zeros(nb,np.int64)
            colhe(y,q,m1,m,sA,pA,sB,pB,BB,cap,*B,c,t); assert t.min()>=0 and c.max()<=cap; ger+=int(t.sum())
            for l,C in zip(acc,B): l.append(np.concatenate([C[j*cap:j*cap+c[j]] for j in range(nb)]))
    K,X,R,D=[np.concatenate(l) if l else np.empty(0,np.int64) for l in acc]; n=[0,0,0]
    tg=time.time()
    if len(K):
        o=np.lexsort((D,K)); K,X,R,D=K[o],X[o],R[o],D[o]; ini=np.r_[0,np.nonzero((np.diff(K)!=0)|(np.diff(D)!=0))[0]+1,len(K)]
        y=novos(X,R,ini,q)==1; n=[int((y&(D<3)).sum()),int((y&(D==3)).sum()),int((y&(D==4)).sum())]
    ok=n==[0,int(r[2]),int(r[3])]; bad+=not ok; tt+=n
    print(m,'gerados',ger,'g<3,3,4:',n,'OK' if ok else f'DIFERENTE {r}','avos',av,'gera %.0fs'%(tg-t1),round(time.time()-T0),flush=True)
print('TOTAL',tt.tolist(),'faixas diferentes',bad); assert not bad
