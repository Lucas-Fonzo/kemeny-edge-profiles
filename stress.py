"""Adversarial check independent of the earlier study scripts. Python 3.10+ and SymPy."""
from collections import Counter, defaultdict
from itertools import combinations, product
from fractions import Fraction as Q
from math import lcm,comb
from sympy.polys.matrices import DomainMatrix
import sympy as sp

if not __debug__: raise RuntimeError("Assertions required")
# Terminals 0,1. Interior order corresponds to old labels 0,2,4,6.
M=((2,4),(2,5),(2,1),(3,5),(3,0),(4,0),(4,1))
pred=[(Q(c),Q(z)) for c,z in [('3/4',0),('3/5','6/5'),('5/9','14/3'),('3/5',-2),('3/5','-26/5'),('3/11','-42/11'),('5/11','38/11')]]
def lap(n,edges):
    L=[[0]*n for _ in range(n)]
    for a,b in edges:
        assert a!=b and L[a][b]==0
        L[a][b]=L[b][a]=-1
        L[a][a]+=1
        L[b][b]+=1
    return L

def K(n,edges):
    # A zero coefficient of t also flags disconnected positive-degree graphs.
    L=lap(n,edges)
    d=[L[i][i] for i in range(n)]
    if min(d)==0:return None
    scale=lcm(*d)
    A=[[(-scale//v)*x for x in row] for row,v in zip(L,d)]
    coeff=DomainMatrix.from_list_sympy(n,n,A).charpoly()
    assert coeff[-1]==0
    if coeff[-2]==0:return None
    return Q(scale*int(coeff[-3]),int(coeff[-2]))

def response(n,edges):
    # Boundary Schur complement evaluated to first order at zero.
    L=sp.Matrix(lap(n,edges))
    def R(v):return Q(int(v.p),int(v.q))
    H=L[:2,:2]
    T=sp.eye(2)
    if n>2:
        B=L[2:,2:]
        if not B.det():return None
        U=-B.inv()*L[2:,:2]
        H=H+L[:2,2:]*U
        T=T.col_join(U)
    deriv=T.T*sp.diag(*list(L.diagonal()))*T
    assert H[0,0]==H[1,1]==-H[1,0]
    assert sum(deriv)==2*len(edges)
    return R(H[0,0]),R(deriv[0,0]-deriv[1,1])

def flip(e):
    return tuple(1-i if i<2 else i for i in e)

def arbitrary():
    pieces=[]
    for n in range(2,5):
        all_edges=list(combinations(range(n),2))
        for flags in product([0,1],repeat=len(all_edges)):
            edges=[e for e,f in zip(all_edges,flags) if f]
            r=response(n,edges)
            if r is not None:pieces.append((n,edges,*r))
    count=nonzero=separated=0
    for n,E,c,x in pieces:
        for m,F,d,y in pieces:
            if not c+d or ((0,1) in E and (0,1) in F):continue
            G=[tuple(i if i<2 else i+n-2 for i in e) for e in F]
            a,b=[K(n+m-2,E+g) for g in [G,list(map(flip,G))]]
            assert b-a==x*y/(2*(len(E)+len(F))*(c+d))
            count+=1
            nonzero+=int(a!=b)
            separated+=int(not c or not d)
    print('Small ordered gluing tests, nonzero differences, separated terminals:',count,nonzero,separated)
    assert response(6,M)==(Q(7,9),0)
    assert [response(6,M[:j]+M[j+1:]) for j in range(7)]==pred

def audit(k,t,b):
    n=2+4*k+t
    blocks=[tuple(tuple(v if v<2 else v+4*i for v in e) for e in M) for i in range(k)]
    P=[(q,w) for w in range(2+4*k,n) for q in (0,1)]+[(0,1)]*b
    m=7*k+len(P)
    V=2*(m-2)
    p=Q(t,2)+b+Q(7*(k-2),9)
    gap=sum(x*y/(p+c+d) for c,x in pred for d,y in pred)/V
    assert gap>0
    ref={}
    mixed=0
    for j in range(1+k//2):
        edges=[flip(e) if i<j else e for i,block in enumerate(blocks) for e in block]+P
        vals={}
        for r in range(3):
            for cut in combinations(range(m),r):
                h=K(n,[e for a,e in enumerate(edges) if a not in cut])
                vals[cut]=h
                if j==0:continue
                if r<2:
                    assert h==ref[cut] and h is not None
                    continue
                a,z=cut
                if z<7*k and a//7<j<=z//7:
                    c,x=pred[a%7]
                    d,y=pred[z%7]
                    assert h-ref[cut]==x*y/((p+c+d)*V)
                elif a<7*j and 7*k<=z<7*k+2*t:
                    twin=(a,7*k+((z-7*k)^1))
                    assert h==ref[twin]
                    mixed+=int(h!=ref[cut])
                else:assert h==ref[cut]
        if not j:ref=vals
        def total(d):return sum(v for cut,v in d.items() if len(cut)==2 and v is not None)
        assert total(vals)-total(ref)==j*(k-j)*gap
        assert sum(v is None for v in vals.values())==3*k+t
        assert len(vals)==1+m+comb(m,2)
    print('k,t,b',k,t,b,'graphs evaluated',(1+k//2)*len(vals),'mixed unequal before reflection',mixed,flush=True)

if __name__=='__main__':
    arbitrary()
    for k,t,b in [(2,t,b) for t in range(4) for b in (0,1)]+[(3,1,1),(4,1,0),(4,2,1)]:
        audit(k,t,b)
