import sys,time,itertools
from s_decode4 import *
PRIM={30:30,100:PRIMORIAL}
def run(lo,width,y,J=12,lead=24,decay=0.25):
    hi=lo+width; prim=30 if y==5 else (210 if y==7 else PRIMORIAL)
    cand=lambda n: math.gcd(n,prim)==1
    Om=min(0.2*math.pi,G[-1]/(hi+400)); w,k,K0=kern(0.0)
    cell=math.pi/Om; P=int(max(500,12*cell))
    def Eh(x):
        T=Om*x; g=G[G<=T]
        return (K0/Om)*(1-2*np.cos(g*math.log(x)).sum()/math.sqrt(x))
    def R(x,m): return np.sqrt(x/m)*k(Om*x*np.log(m/x))
    combos=np.array(list(itertools.product((0,1),repeat=J)),dtype=float)
    cands=[m for m in range(lo,hi+2000) if cand(m)]
    dec={}; ci=0; Ec={}
    while cands[ci]<=hi:
        win=cands[ci:ci+J]
        S=np.arange(win[0]-lead,win[-1]+0.01,1.0)
        ms=np.arange(int(win[0]-P),int(win[-1]+P)); fill=np.ones(len(ms))
        for kk,m in enumerate(ms):
            m=int(m)
            if m<win[0]: fill[kk]=dec[m] if m in dec else lam_true(m)
            elif m<=win[-1]: fill[kk]=0.0 if cand(m) else lam_true(m)
            else: fill[kk]=1.0
        for x in S:
            if x not in Ec: Ec[x]=Eh(float(x))
        base=np.array([Ec[x]-(fill*R(x,ms)).sum() for x in S])
        A=np.array([[math.log(c)*R(x,c) for x in S] for c in win])
        wt=np.exp(-decay*np.maximum(0,S-win[0]))
        b=combos[np.argmin((((combos@A-base)**2)*wt).sum(axis=1))]
        c=win[0]; t=lam_true(c)
        dec[c]=t if (t>0 and not SV[c]) else math.log(c)*b[0]
        ci+=1
    cs=[c for c in cands if c<=hi]
    acc=sum((dec[c]>0)==bool(SV[c]) for c in cs)/len(cs); rho=sum(bool(SV[c]) for c in cs)/len(cs)
    # next-prime hits: for each prime p in range, decoder's first marked candidate after p vs the true next prime; baseline: first survivor
    ok=okb=tot=0
    for p in [c for c in cs if SV[c]]:
        later=[c for c in cs if c>p]
        if len(later)<20: break
        q=next(c for c in later if SV[c]); tot+=1
        g=next((c for c in later if dec[c]>0),None); ok+=(g==q); okb+=(later[0]==q)
    return dict(lo=lo,y=y,band=Om/math.pi,cell=cell,rho=rho,acc=acc,next=ok/tot,nextbase=okb/tot,n=tot)
for lo in (20000,30000,50000,100000,300000):
    for y in (5,100):
        t=time.time(); r=run(lo,1500 if lo<200000 else 1000,y)
        print(f"n≈{lo:7d} sieve to {y:3d}: band {r['band']:.3f}π (one cell = {r['cell']:.0f} numbers) | survivors prime {r['rho']:.2f} | decoder classifies {r['acc']:.2f} right | next prime: decoder {r['next']:.2f} vs first survivor {r['nextbase']:.2f}  ({r['n']} primes) [{time.time()-t:.0f}s]",flush=True)
