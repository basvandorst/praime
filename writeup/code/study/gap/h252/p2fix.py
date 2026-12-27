import numpy as np, math, json
N=2_000_000
cnt=np.zeros(N+1,dtype=np.int32)
for a in range(1,math.isqrt(N)+1): cnt[a*a::a]+=1
issq=np.zeros(N+1,dtype=np.int32); issq[[s*s for s in range(1,math.isqrt(N)+1)]]=1
d=2*cnt-issq
spf=np.zeros(N+1,dtype=np.int32)
for p in range(2,math.isqrt(N)+1):
    if spf[p]==0: spf[p*p::p]=np.where(spf[p*p::p]==0,p,spf[p*p::p])
for p in range(2,N+1):
    if spf[p]==0: spf[p]=p
def exps(n):
    e={}
    while n>1:
        p=int(spf[n]);c=0
        while n%p==0: n//=p;c+=1
        e[p]=c
    return e
def shape(n,sqres):
    odd=[c for c in exps(n).values() if c%2==1]
    if not odd: return int(d[n])%4==sqres
    return len(odd)==1 and odd[0]%4==1
for sqres in (1,3):
    f=sum(1 for n in range(1,N+1) if (int(cnt[n])%2==1)!=shape(n,sqres))
    print('square clause d = %d mod 4 : failures %d'%(sqres,f))
# A_1 decomposition (bit 1 of d): d = 2 mod 4 (nonsquares) or d = 3 mod 4 (squares)
b1=int(np.count_nonzero((d[1:N+1]>>1)&1))
a=int(np.count_nonzero(d[1:N+1]%4==2)); b=int(np.count_nonzero(d[1:N+1]%4==3))
sqs=int(np.count_nonzero(((d[1:N+1]%4==3)&(issq[1:N+1]==1))))
print('|A_1| =',b1,' d=2mod4:',a,' d=3mod4:',b,' of which squares:',sqs,' sum ok:',b1==a+b)
json.dump({'b1':b1,'d2mod4':a,'d3mod4':b,'d3mod4_squares':sqs},open('p2fix.json','w'))
