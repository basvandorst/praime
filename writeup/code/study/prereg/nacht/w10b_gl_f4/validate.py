import itertools
from gf import *
def mob(n):
    m,res,p=n,1,2
    while p*p<=m:
        if m%p==0:
            m//=p
            if m%p==0: return 0
            res=-res
        p+=1
    if m>1: res=-res
    return res
for r,nmax in ((1,10),(2,6),(3,4)):
    K=Field(r);q=K.q
    for n in range(1,nmax+1):
        pred=sum(mob(n//d)*q**d for d in range(1,n+1) if n%d==0)//n
        c=0;tot=[0]*(n+1)
        for coeffs in itertools.product(range(q),repeat=n):
            f=list(coeffs)+[1]
            w=omega(K,f)
            c+= (w==1)
            tot[w]+=1
        print(f"q={q} n={n} irreducible counted={c} moebius={pred} {'OK' if c==pred else 'FAIL'} sum_lambda={sum((-1)**w*tot[w] for w in range(n+1))}")
