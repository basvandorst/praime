import sys, math, zpred
n=int(sys.argv[1]); m=n-2; N=1<<m
irr=[p for p in zpred.irreducibles(m-1)]
fac=[[] for _ in range(N)]
for g in range(1,N):
    fac[g]=[p for p in irr if zpred.deg(p)<=zpred.deg(g) and zpred.pmod(g,p)==0]
K3=16.0
for d in range(2,62):
    q=2.0**d; K3*=math.exp(zpred.Icount(d)*(math.log1p(-3/q)-3*math.log1p(-1/q)))
tot=0.0
for g1 in range(1,N):
    s1=set(fac[g1])
    for g2 in range(1,N):
        if g2==g1: continue
        s2=set(fac[g2]); s3=set(fac[g1^g2])
        v=1.0
        for p in s1|s2|s3:
            q=2.0**zpred.deg(p)
            if p in s1 and p in s2: v*=(q-1)/(q-3)
            else: v*=(q-2)/(q-3)
        tot+=v
print(n,"sumS3 brute %.10e"%(K3*tot))
