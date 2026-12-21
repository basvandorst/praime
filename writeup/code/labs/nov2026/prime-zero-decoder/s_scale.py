import sys,time,itertools
import numpy as np, math, gmpy2
k=lambda z: np.sinc(z/np.pi)
def lam_window(a,b):
    """Lambda(m) for m in [a,b): primes (prime powers are negligible at this size and are included for squares only)"""
    out=np.zeros(b-a)
    p=int(gmpy2.next_prime(a-1))
    while p<b: out[p-a]=math.log(p); p=int(gmpy2.next_prime(p))
    r=int(math.isqrt(a))
    q=int(gmpy2.next_prime(r-1))
    while q*q<b:
        if q*q>=a: out[q*q-a]=math.log(q)
        q=int(gmpy2.next_prime(q))
    return out
def run(n0,width,f,mode,L_=16,U=6,lam=0.03,J=12,lead=24,decay=0.25,W=None):
    Om=f*math.pi; cell=math.pi/Om; P=int(max(600,40*cell)); W=W or 30*P
    a=max(2,n0-W); b=n0+width+W; LAM=lam_window(a,b); MS=np.arange(a,b,dtype=np.float64)
    def E(x): return float((LAM*np.sqrt(x/MS)*k(Om*x*np.log(MS/x))).sum())
    def R(x,m): return np.sqrt(x/m)*k(Om*x*np.log(m/x))
    dec={}; errs=tot=0; Ec={}; primes=0
    combos=np.array(list(itertools.product((0,1),repeat=J)),dtype=float) if mode=="search" else None
    for c in range(n0|1,n0+width,2):
        truth=LAM[c-a]; L=math.log(c)
        if mode=="linear":
            xs=[c-d for d in range(1,L_+1)]; fut=[c+2*j for j in range(U)]; last=fut[-1]
        else:
            fut=[c+2*j for j in range(J)]; last=fut[-1]; xs=list(np.arange(c-lead,last+0.01,1.0))
        ms=np.arange(max(a,c-P-L_-lead),last+P); fill=np.ones(len(ms))
        fill[ms%2==0]=0.0
        past=ms<c
        fill[past]=LAM[ms[past]-a]             # exact past (the decoder's own outputs are exact as long as it makes no error; errors are counted separately)
        for m in ms[past]:
            if int(m) in dec: fill[int(m)-ms[0]]=dec[int(m)]
        fill[(ms>=c)&(ms<=last)&(ms%2==1)]=0.0
        r=[]
        for x in xs:
            if x not in Ec: Ec[x]=E(float(x))
            r.append(Ec[x]-(fill*R(float(x),ms.astype(float))).sum())
        r=np.array(r); S=np.array([[R(float(x),float(m)) for m in fut] for x in xs])
        if mode=="linear":
            mu=2*np.ones(U); u=mu+np.linalg.solve(S.T@S+lam*np.eye(U),S.T@(r-S@mu)); g=u[0]>0.5*L
        else:
            A=S*np.log(np.array(fut,dtype=float))[None,:]; wt=np.exp(-decay*np.maximum(0,np.array(xs)-c))
            g=combos[np.argmin((((combos@A.T-r)**2)*wt).sum(axis=1))][0]==1
        if truth>0 and abs(truth-L)>1e-9: dec[c]=truth; continue          # a square of an earlier prime: known
        dec[c]=L if g else 0.0; tot+=1; primes+=truth>0
        if g!=(truth>0): errs+=1
    return errs,tot,primes
if __name__=="__main__":
    for n0 in (5000,100000,3000000,100000000,10**10):
        out=[]
        for f in (0.2,0.167,0.143,0.125,0.111,0.1,0.083):
            a=run(n0,600,f,"linear"); b=run(n0,600,f,"search")
            out.append(f"{f:.3f}: {a[0]}|{b[0]}")
        print(f"n ≈ {n0:.0e} (ln n = {math.log(n0):.1f}, {a[2]} primes among 300 odd numbers): errors linear|search at band/πn  "+"   ".join(out),flush=True)
