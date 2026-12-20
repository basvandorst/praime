import sys, random, itertools
from law import G
from np import params
q=int(sys.argv[1]); d=int(sys.argv[2]); trials=int(sys.argv[3]); seed=int(sys.argv[4]) if len(sys.argv)>4 else 1
random.seed(seed)
p,r=params(q)
if q==4:
    def fa(a,b): return a^b
    def fm(a,b):
        a0,a1,b0,b1=a&1,a>>1,b&1,b>>1
        return ((a0&b0)^(a1&b1))|(((a0&b1)^(a1&b0)^(a1&b1))<<1)
else:
    def fa(a,b): return (a+b)%q
    def fm(a,b): return (a*b)%q
def neg(a): return [b for b in range(q) if fa(a,b)==0][0]
def enc(v): return sum(c*q**i for i,c in enumerate(v))
def dec(x): return [(x//q**i)%q for i in range(d)]
def mulmod(a,b,P):
    t=[0]*(2*d-1)
    for i in range(d):
        for k in range(d): t[i+k]=fa(t[i+k],fm(a[i],b[k]))
    for i in range(2*d-2,d-1,-1):
        c=t[i]
        if c:
            for k in range(d+1): t[i-d+k]=fa(t[i-d+k],neg(fm(c,P[k])))
    return t[:d]
Q=q**d; N=Q-1
for code in range(Q):
    P=dec(code)+[1]
    if P[0]==0: continue
    for gc in range(q,Q):
        g=dec(gc); x=[1]+[0]*(d-1); seen={}
        ok=True
        for a in range(N):
            e=enc(x)
            if e in seen: ok=False; break
            seen[e]=a; x=mulmod(x,g,P)
        if ok: break
    if ok and len(seen)==N: break
log=seen; exp=[0]*N
for e,a in log.items(): exp[a]=e
add=[[enc([fa(x,y) for x,y in zip(dec(u),dec(v))]) for v in range(Q)] for u in range(Q)]
def mul(u,v):
    if u==0 or v==0: return 0
    return exp[(log[u]+log[v])%N]
def powk(u,k):
    if u==0: return 0
    return exp[(log[u]*k)%N]
def span(basis,off):
    pts=[off]
    for b in basis:
        new=[]
        for x in pts:
            for c in range(q):
                cb=mul(c if c<q else 0, b) if c else 0
                new.append(add[x][cb] if c else x)
        pts=new
    return pts
def scal(c,b):
    if c==0: return 0
    return mul(c,b)
def span2(basis,off):
    pts=[off]
    for b in basis:
        pts=[add[x][scal(c,b)] for x in pts for c in range(q)]
    return pts
above_nonzero=0; above_tot=0; at_zero=0; at_tot=0
for tr in range(trials):
    k=random.randrange(1,N)
    n0=G(k,q,d)
    for n in (n0,n0+1):
        if n>d or n==0: continue
        while True:
            basis=[random.randrange(1,Q) for _ in range(n)]
            pts=span2(basis,0)
            if len(set(pts))==q**n: break
        off=random.randrange(Q)
        s=0
        for x in pts: s=add[s][powk(add[x][off],k)]
        if n==n0: at_tot+=1; at_zero+=(s==0)
        else: above_tot+=1; above_nonzero+=(s!=0)
print(f"q={q} d={d} trials={trials}: n=G(k)+1 nonzero {above_nonzero}/{above_tot}; n=G(k) zero {at_zero}/{at_tot}")
