from itertools import combinations
from stress import K
from fractions import Fraction as Q
from collections import Counter
from pathlib import Path
from csv import writer
left=['04','06','09','26','28','48','49']
right=['15','17','19','37','38','58','59']
xy=[(37,122),(283,122),(82,28),(238,28),(104,98),(216,98),(28,59),(292,59),(160,20),(160,156)]
def draw(name,rev):
    points=xy.copy()
    if rev:
        for i in [1,3,5,7]:
            x,y=points[i]
            points[i]=(x,176-y)
    edges=left+[e.translate(str.maketrans('89','98')) if rev else e for e in right]
    svg=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 320 176" width="320" height="176">']
    for e in edges:
        (x,y),(a,b)=[points[int(v)] for v in e]
        color='#af481b' if e in ('19','38','18','39') else '#08766f' if e in left else '#243f60'
        svg.append(f'<path d="M{x} {y}L{a} {b}" stroke="{color}" stroke-width="2.7"/>')
    for i,(x,y) in enumerate(points):
        c='#243f60' if i>=8 or i%2 else '#08766f'
        f,t=(c,'white') if i>=8 else ('white',c)
        svg.append(f'<circle cx="{x}" cy="{y}" r="12" stroke="{c}" stroke-width="2" fill="{f}"/><text x="{x}" y="{y+5}" font-family="Arial" font-size="15" font-weight="bold" text-anchor="middle" fill="{t}">{i}</text>')
    Path(name+'.svg').write_text(''.join(svg)+'</svg>')
    profiles=[]
    for r in range(3):
        vals=[]
        for cut in combinations(edges,r):
            v=K(10,[tuple(map(int,e)) for e in edges if e not in cut])
            out.writerow([name,*list(cut),*['']*(2-r),str(v) if v else 'disconnected'])
            vals.append(v)
        profiles.append(vals)
    return profiles
with open('witness.csv','w',newline='') as fp:
    out=writer(fp)
    out.writerow(['graph','edge1','edge2','K'])
    a,b=draw('A',False),draw('B',True)
assert a[:2]==b[:2] and a[0]==[Q(713,63)]
assert all(x[2].count(None)==6 for x in (a,b))
u,v=[list(filter(None,x[2])) for x in (a,b)]
assert (max(u),max(v),sum(v)-sum(u))==(Q(374,23),Q(244,15),Q(19285439,68010800))
print(a[1],max(u),max(v),sum(v)-sum(u))
