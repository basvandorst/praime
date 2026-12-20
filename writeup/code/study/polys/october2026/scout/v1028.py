import time
from gmpy2 import is_prime
import numpy as np
d=9699690; L=10
t=time.time()
TOP=60_000_000; LIM=TOP+9*d+1
s=np.ones(LIM//2+1,dtype=bool);s[0]=False
for i in range(3,int(LIM**.5)+1,2):
    if s[i//2]: s[i*i//2::i]=False
cand=np.nonzero(s[:TOP//2])[0]*2+1; cand=cand[cand>2]
ok=cand
for k in range(1,10): ok=ok[s[(ok+k*d)//2]]
pool=sorted(int(x) for x in ok)
print('pool',len(pool),'sieve',round(time.time()-t,1),'s')
def divisors(m): return [k for k in range(1,m+1) if m%k==0]
def mobius(n):
    r=1;k=2;m=n
    while k*k<=m:
        if m%k==0:
            m//=k
            if m%k==0: return 0
            r=-r
        k+=1
    if m>1: r=-r
    return r
def build(I):
    J=len(I)
    D={j:I[j-1]+d*L-I[j] for j in range(1,J)}
    return {m:sum(mobius(m//k)*D[k] for k in divisors(m)) for m in range(1,J)}
MARGIN=20000
def slope_ok(I):
    B=build(I)
    if any(B[m]<MARGIN for m in B): return False
    return d+1-sum(-(-(B[m]+1)//(m*L)) for m in B)>0
def realize(I):
    J=len(I); B=build(I)
    A={m:-(-(B[m]+1)//(m*L)) for m in B}
    S=d+1-sum(A.values())
    if S<=0: return None
    N=J*L; c=I[0]
    terms=[(S,S*N+1),(c-1,c)]+[(A[m],B[m]) for m in sorted(B)]
    f=lambda n: sum((a*n)%b for a,b in terms)
    vals=[f(n) for n in range(1,N)]
    if vals!=[I[n//L]+d*(n%L) for n in range(1,N)]: return None
    return terms,vals
best=None
def dfs(I,J,deadline):
    global best
    if time.time()>deadline: return
    if len(I)==J:
        r=realize(I)
        if r: best=(I[:],r)
        return
    for x in (pool if len(I)>1 else sorted(pool)):
        if x in I: continue
        I.append(x)
        if len(I)==1 or slope_ok(I):
            dfs(I,J,deadline)
            if best: return
        I.pop()
for J in [5,8,13,16,20,25]:
    best=None
    dfs([],J,time.time()+6)
    if not best: print('J',J,'none found in 6s'); continue
    I,(terms,vals)=best
    print('J',J,'blocks; intercepts',I)
    print('n=1..',J*L-1,': all prime',all(is_prime(v) for v in vals),'distinct',len(set(vals)),'count',len(vals),'min',min(vals),'max',max(vals))
    print('terms (A_i,B_i):',terms)
    print('f(n) = '+' + '.join(f'({a}*n mod {b})' for a,b in terms))
print('time',round(time.time()-t,1))
