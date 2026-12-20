from mods import deg, pmod, clmul
from engine import gcd
def mulm(a,b,m): return pmod(clmul(a,b),m)
def powm(a,e,m):
    r=1; a=pmod(a,m)
    while e:
        if e&1: r=mulm(r,a,m)
        a=mulm(a,a,m); e>>=1
    return r
def invm(a,m):
    D=deg(m)
    for x in range(1,1<<D):
        if mulm(a,x,m)==1: return x
    return None
MATS=[(1,0,0,1),(1,1,0,1),(0,1,1,0),(1,0,1,1),(1,1,1,0),(0,1,1,1)]
def apply_poly(M,f,n):
    a,b,c,d=M
    num=(a<<1)|b; den=(c<<1)|d
    r=0
    for i in range(n+1):
        if f>>i&1:
            term=1
            for _ in range(i): term=clmul(term,num)
            for _ in range(n-i): term=clmul(term,den)
            r^=term
    return r
def stabilizer(m):
    D=deg(m); out=[]
    for M in MATS:
        g=apply_poly(M,m,D)
        if g==m: out.append(M)
    return out
def class_map(M,m,n):
    a,b,c,d=M; D=deg(m)
    num=(a<<1)|b; den=(c<<1)|d
    di=invm(den,m)
    if di is None: return None
    x=mulm(num,di,m)
    dn=powm(den,n,m)
    mp={}
    for r in range(1,1<<D):
        if gcd(m,r)!=1: continue
        v=0; xp=1
        for i in range(D):
            if r>>i&1: v^=xp
            xp=mulm(xp,x,m)
        mp[r]=mulm(v,dn,m)
    return mp
def orbits(m,n):
    st=stabilizer(m); maps=[class_map(M,m,n) for M in st]
    maps=[mp for mp in maps if mp]
    D=deg(m); G=[r for r in range(1,1<<D) if gcd(m,r)==1]
    par={r:r for r in G}
    def find(x):
        while par[x]!=x: x=par[x]
        return x
    for mp in maps:
        for r in G:
            a,b=find(r),find(mp[r])
            if a!=b: par[a]=b
    orb={}
    for r in G: orb.setdefault(find(r),[]).append(r)
    return sorted(sorted(o) for o in orb.values())
