from lib import *
import math,sys
n=int(sys.argv[1]); M=1<<n
C=load('C',n); S=load('S',n)
D=[C[h]/math.sqrt(2*S[h]) if S[h] else 0 for h in range(M)]
def rev(h,k):
    r=0
    for i in range(k): 
        if h>>i&1: r|=1<<(k-1-i)
    return r
def sq(h):
    r=0;i=0
    while h:
        if h&1: r|=1<<(2*i)
        h>>=1;i+=1
    return r
maps={
 'h+1':lambda h:h^1,'h+t':lambda h:h^2,'h+t^(n-1)':lambda h:h^(1<<(n-1)),
 't*h (same n)':lambda h:(h<<1) if h<(M>>1) else None,
 'rev_n(h)':lambda h:rev(h,n),
 'h(t+1)':subst1,
 'h(t^2)':lambda h: sq(h) if sq(h)<M else None,
 'h^2 as clmul':lambda h: clmul(h,h) if clmul(h,h)<M else None,
 'h*(t+1)':lambda h: clmul(h,3) if clmul(h,3)<M else None,
 'h xor complement':lambda h: h^(M-1),
}
import random
random.seed(1)
hs=random.sample(range(1,M),min(M-1,200000))
for name,fn in maps.items():
    xs=[];ys=[]
    for h in hs:
        g=fn(h)
        if g is None or g==0 or g==h or g>=M: continue
        xs.append(D[h]); ys.append(D[g])
    k=len(xs); r=sum(a*b for a,b in zip(xs,ys))/math.sqrt(sum(a*a for a in xs)*sum(b*b for b in ys))
    print(f'{name:18s} K={k} corr={r:.4f} (1/sqrtK={1/math.sqrt(k):.4f})')
