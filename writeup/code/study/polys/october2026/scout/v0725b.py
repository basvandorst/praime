from sympy import primerange
from math import log, gcd
from sympy.ntheory.modular import solve_congruence
K=362
P=list(primerange(2,K+1))
def vp(a,p):
    v=0
    while a%p==0: a//=p; v+=1
    return v
def expo(A,p):
    cong=[(vp(a,p),a) for a in A]
    r=solve_congruence(*cong)
    if r is None: return None
    e,m=r; mx=max(c[0] for c in cong)
    while e<mx: e+=m
    return e
def cost(A):
    s=0.0
    for p in P:
        if p>max(A) and all(a%p for a in A): continue
        e=expo(A,p)
        if e is None: return None
        s+=e*log(p)
    return s
best=[2**75*3**40*5**96]; best=[log(best[0])+1e-9]; bestA=[None]
def dfs(A,start):
    if len(A)==4:
        c=cost(A)
        if c is not None and c<=best[0]: best[0]=c; bestA[0]=list(A); print(A,c/log(10))
        return
    for a in range(start,K+1):
        if a*log(2)+log(a)>best[0]: break
        B=A+[a]; c=cost(B)
        if c is None or c>best[0]: continue
        dfs(B,a+1)
dfs([],2)
print('best',bestA,best[0]/log(10))
