import sys
from functools import lru_cache
from np import *

def G(m,q,d):
    p,r=params(q)
    units=[]
    for e in range(r*d):
        units += [p**(e%r)]*((m//p**e)%p)
    if r==1:
        return len(units)//(p-1) if p>2 else len(units)
    A=units.count(1); B=units.count(2)
    best=0
    for t in range(min(A,B)+1):
        best=max(best,t+(A-t)//3+(B-t)//3)
    return best

def hodge(q,d,j):
    N=q**d-1; even=(j%(q-1)==0)
    deg=d-2 if even else d-1
    a=G(N-j,q,d)-even; b=G(j,q,d)-even
    m=deg-a-b
    return [F(0)]*a+[F(1,2)]*m+[F(1)]*b

def check(fn,verbose=False):
    rows=load(fn)
    tot=len(rows); eq=0; above=0; bad=0; exc=[]
    for x in rows:
        h=hodge(x['q'],x['d'],x['j'])
        sl=x['sl']
        n0=sl.count(0); n1=sl.count(1)
        if sl==h: eq+=1
        if n0<=h.count(0) and n1<=h.count(1): above+=1
        else: bad+=1
        if sl!=h: exc.append((x['P'],x['j'],[str(s) for s in sl],[str(s) for s in h]))
    print(fn,'chars',tot,'NP==HP',eq,'bound ok',above,'bound violated',bad,'non-HP',len(exc))
    if verbose:
        for e in exc[:20]: print('  ',e)
    return rows,exc

if __name__=='__main__':
    for fn in sys.argv[1:]: check(fn,True)
