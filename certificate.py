"""Independent rational-function positivity certificate and two negative controls."""
from stress import K,M,flip,pred,sp
if not __debug__:raise RuntimeError()
p=sp.Symbol("p")
gap=sp.cancel(sum(x*y/(p+c+d) for c,x in pred for d,y in pred))
num,den=[sp.Poly(v,p) for v in gap.as_numer_denom()]
assert all(v>0 for P in (num,den) for v in P.all_coeffs())
print("Numerator, denominator degrees:",num.degree(),den.degree())
print("All coefficients positive, including both constant terms.")
print("V' * gap =",sp.factor(gap))
star=K(4,[(0,1),(0,2),(0,3)])
path=K(4,[(0,1),(0,2),(1,3)])
assert star!=path
print("Unbalanced twist control:",star,path)
B=[tuple(v if v<2 else v+4 for v in e) for e in M]
def crossed(rev):
    return [K(11,list(M)+[flip(e) if rev else e for i,e in enumerate(B) if i!=1]+[(1-q,10)]) for q in [0,1]]
a,b=crossed(False),crossed(True)
assert a!=b and a==b[::-1]
print("Mixed cut control",a,b)
