import sys, random, math
from sympy import primerange, n_order
L=int(sys.argv[1]); PM=int(sys.argv[2]); seed=int(sys.argv[3]); W=float(sys.argv[5])
random.seed(seed)
ps=[p for p in primerange(3,PM) if p!=5 and L%n_order(10,p)==0]
cv={}
for p in ps:
    D={}
    t=1
    for i in range(L):
        for d in range(1,10):
            x=(-d*t)%p
            D.setdefault(x,set()).add((i,d))
        t=t*10%p
    cv[p]=D
U=set((i,d) for i in range(L) for d in range(1,10))
best=None
for trial in range(int(sys.argv[4])):
    rem=set(U); used={}; avail=list(ps)
    while rem and avail:
        bc=None
        for p in avail:
            for x,s in cv[p].items():
                c=len(s&rem)
                if c==0: continue
                sc=c/(1+W*math.log(p))*(1+0.2*random.random())
                if bc is None or sc>bc[0]: bc=(sc,p,x)
        if bc is None: break
        _,p,x=bc
        used[p]=x; rem-=cv[p][x]; avail.remove(p)
    prod=math.prod(used)
    if not rem and (best is None or prod<best[0]): best=(prod,dict(used))
    print(trial,len(rem),len(used), len(str(prod)))
print(len(ps),ps[:40])
print(best)
