import sys, math, itertools
q=int(sys.argv[1]); n=int(sys.argv[2])
def trim(a):
    a=list(a)
    while a and a[-1]==0: a.pop()
    return tuple(a)
def pmod(a,p):
    a=list(a); dp=len(p)-1
    while len(a)-1>=dp and any(a):
        while a and a[-1]==0: a.pop()
        if len(a)-1<dp: break
        c=a[-1]; sh=len(a)-1-dp
        for k in range(dp+1): a[sh+k]=(a[sh+k]-c*p[k])%q
    return trim(a)
def polys(d):  # monic of degree d
    for c in itertools.product(range(q),repeat=d): yield tuple(c)+(1,)
irr={}
for d in range(1,n):
    irr[d]=[]
    for p in polys(d):
        ok=True
        for e in range(1,d//2+1):
            for f in irr[e]:
                if pmod(p,f)==(): ok=False;break
            if not ok: break
        if ok: irr[d].append(p)
def mu(x):
    m=1;p=2
    while p*p<=x:
        if x%p==0:
            x//=p
            if x%p==0: return 0
            m=-m
        p+=1
    if x>1: m=-m
    return m
def Icount(d): return sum(mu(e)*q**(d//e) for e in range(1,d+1) if d%e==0)//d
lam=lambda nu,nm:(1-nu/nm)/(1-1/nm)**4
Ctail=1.0
for d in range(n,80):
    nm=float(q)**d; Ctail*=math.exp(Icount(d)*math.log1p((-6*nm*nm+4*nm-1)/(nm-1)**4)) if d<60 else 1.0
G=[trim(c) for c in itertools.product(range(q),repeat=n)]
def add(a,b,s=1):
    L=max(len(a),len(b)); a=list(a)+[0]*(L-len(a)); b=list(b)+[0]*(L-len(b)); return trim([(x+s*y)%q for x,y in zip(a,b)])
res={}
for g in G:
    res[g]=[pmod(g,p) for d in irr for p in irr[d]]
norms=[float(q)**d for d in irr for p in irr[d]]
tot=0.0
for g in G:
    if g==(): continue
    for g2 in G:
        if g2==() or g2==g or add(g,g2)==(): continue
        s=add(g,g2); v=Ctail
        for i,nm in enumerate(norms):
            nu=len({(),res[g][i],res[g2][i],res[s][i]}); v*=lam(nu,nm)
            if v==0: break
        tot+=v
print("q",q,"n",n,"sum_nd S4 =",repr(tot))
