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
def ranges(B,J):
    R={}
    for m in B:
        q=(J-1)//m
        lo=-(-(B[m]+1)//(m*L))
        hi=(B[m]*(q+1)-1)//(m*L*(q+1)-1)
        R[m]=(lo,hi)
    return R
def disjoint(x,I): return all((x-y)%d!=0 or abs(x-y)>=10*d for y in I)
def realize(I,biglinear):
    J=len(I); B=build(I); N=J*L; c=I[0]
    R=ranges(B,J)
    if any(R[m][0]>R[m][1] for m in R): return None
    lo=sum(R[m][0] for m in R); hi=sum(R[m][1] for m in R)
    if biglinear:
        if lo>d: return None
        A={m:R[m][0] for m in R}; dc=1; S=d+dc-lo
        terms=[(S,S*N+1),(c-dc,c)]
    else:
        dcmax=c//N
        need=None
        for dc in range(1,dcmax+1):
            if lo<=d+dc<=hi: need=dc;break
        if need is None: return None
        dc=need; extra=d+dc-lo; A={}
        for m in sorted(R):
            take=min(extra,R[m][1]-R[m][0]); A[m]=R[m][0]+take; extra-=take
        terms=[(c-dc,c)]
    terms+=[(A[m],B[m]) for m in sorted(B)]
    f=lambda n: sum((a*n)%b for a,b in terms)
    vals=[f(n) for n in range(1,N)]
    if vals!=[I[n//L]+d*(n%L) for n in range(1,N)]: return None
    return terms,vals
best=None
def dfs(I,J,deadline,biglinear):
    global best
    if time.time()>deadline: return
    if len(I)==J:
        r=realize(I,biglinear)
        if r: best=(I[:],r)
        return
    for x in pool[::-1] if len(I)>1 else pool:
        if x in I or not disjoint(x,I): continue
        I.append(x)
        B=build(I)
        if all(B[m]>=MARGIN for m in B):
            dfs(I,J,deadline,biglinear)
            if best: return
        I.pop()
def report(tag,I,terms,vals,J):
    print(tag,'J',J,'intercepts',I)
    print('  n=1..',J*L-1,'all prime',all(is_prime(v) for v in vals),'distinct',len(set(vals)),'of',len(vals),'terms',len(terms))
    print('  f(n) = '+' + '.join(f'({a}*n mod {b})' for a,b in terms))
for J in []:
    best=None; dfs([],J,time.time()+10,False)
    if best: I,(terms,vals)=best; report('FIVE-TERM-STYLE',I,terms,vals,J)
    else: print('no-biglinear J',J,'none in 10s')
for J in [13,20]:
    best=None; dfs([],J,time.time()+22,True)
    if best: I,(terms,vals)=best; report('BIG',I,terms,vals,J)
    else: print('biglinear J',J,'none in 6s')
print('time',round(time.time()-t,1))
