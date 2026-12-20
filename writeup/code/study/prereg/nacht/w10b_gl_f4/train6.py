from nc import *
irr=[f for f in range(2,1<<8) if is_irred(f)]
res={}
for d in range(3,9):
    for L in range(1<<d,1<<(d+1)):
        A,R,R2=setup(L)
        if deg(A)<1: continue
        g=gcd(R,deriv(R)) if deriv(R) else R
        rad=divmod2(R,g)[0]
        M=divmod2(R2,rad)[0]
        rows=[]
        for P in irr:
            v=vec(P,1,M)
            if v is None: continue
            rows.append((v,(1-lam(compose(P,L)))//2))
        ok=solve(rows) is not None
        sq=deg(g)==0
        res[(sq,ok)]=res.get((sq,ok),0)+1
for k,v in sorted(res.items()): print("q=2 train modulus R^2/rad(R): R_squarefree=%s consistent=%s: %d"%(k+(v,)))
