def deg(a): return a.bit_length()-1
def rem(f,g):
    dg=deg(g)
    while deg(f)>=dg: f^=g<<(deg(f)-dg)
    return f
def irr(f):
    d=deg(f)
    for g in range(2,1<<(d//2+1)):
        if deg(g)>=1 and deg(g)<=d//2 and rem(f,g)==0: return False
    return d>=1
P=[p for p in range(2,64) if irr(p)]
seen=set(); cnts=set()
for h in range(1,256):
    for k in range(1,256):
        if k==h: continue
        for p in P:
            r={0,rem(h,p),rem(k,p),rem(h^k,p)}
            c=(rem(h,p)==0)+(rem(k,p)==0)+(rem(h^k,p)==0)
            seen.add((len(r),c)); cnts.add(c)
print("observed (nu, #divided) pairs:",sorted(seen))
