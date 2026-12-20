import sys
from fractions import Fraction as F
from collections import defaultdict

def params(q):
    for p in (2,3,5,7):
        r=0; x=1
        while x<q: x*=p; r+=1
        if x==q: return p,r

def sdig(j,p,L):
    s=0
    for _ in range(L): s+=j%p; j//=p
    return s

def newton(vals):
    pts=[(i,v) for i,v in enumerate(vals)]
    hull=[pts[0]]
    i=0; n=len(pts)-1
    slopes=[]
    while i<n:
        best=None
        for k in range(i+1,n+1):
            s=F(pts[k][1]-pts[i][1],k-i)
            if best is None or s<best[0] or (s==best[0]): 
                if best is None or s<best[0] or k>best[1]: best=(s,k)
        slopes += [best[0]]*(best[1]-i)
        i=best[1]
    return slopes

def load(fn):
    rows=[]
    for line in open(fn):
        a=list(map(int,line.split()))
        q,d,P,j,osz,even=a[:6]; vals=a[6:]
        p,r=params(q)
        M=r*d+2
        assert vals[-1]<M, (fn,line)
        sl=[s/r for s in newton(vals)]
        rows.append(dict(q=q,d=d,P=P,j=j,osz=osz,even=even,vals=vals,sl=sl,p=p,r=r))
    return rows
