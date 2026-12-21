import sys, itertools
from harness import *
G=np.loadtxt("zeros.txt")
def lam_true(m):
    if m<2: return 0.0
    for q in PR:
        q=int(q)
        if q*q>m: return math.log(m)
        if m%q==0:
            k=m
            while k%q==0: k//=q
            return math.log(q) if k==1 else 0.0
def Ehat(xs,Om):
    out=np.empty(len(xs))
    for i,x in enumerate(xs):
        T=Om*x; g=G[G<=T]
        A=((1-g/T)*np.cos(g*math.log(x))).sum()
        out[i]=(2*math.pi/Om)*(1-2*A/math.sqrt(x))
    return out
def R(x,m,Om):
    z=Om*x*np.log(m/x)/2
    return np.sqrt(x/m)*np.sinc(z/np.pi)**2
def check_model(Om,x0=3000.0):
    xs=np.array([x0,x0+0.5,x0+7,x0+11.5]); e=Ehat(xs,Om)
    ms=np.arange(2,60000); L=np.array([lam_true(int(m)) for m in ms])
    mod=np.array([(L*R(x,ms,Om)).sum() for x in xs])
    return np.abs(e-mod).max()
def decode(lo,hi,Om,J=12,P=1500,cand=lambda n:n%2==1,commit=1):
    if Om*(hi+J*6+10)>G[-1]: return None
    known={m:lam_true(m) for m in range(max(2,lo-P-50),lo)}
    xs=np.arange(lo-6,hi+6*J+10,0.5); E=Ehat(xs,Om); xi={float(x):i for i,x in enumerate(xs)}
    combos=np.array(list(itertools.product((0,1),repeat=J)),dtype=float)
    n=lo; errs=0; tot=0; dec={}
    cands=[m for m in range(lo,hi+6*J+20) if cand(m)]
    ci=0
    while ci<len(cands) and cands[ci]<=hi:
        win=cands[ci:ci+J]; S=np.arange(win[0]-3,win[-1]+0.5,0.5)
        ms=np.arange(int(win[0]-P),int(win[-1]+P)); fill=np.ones(len(ms))
        for k,m in enumerate(ms):
            m=int(m)
            if m<win[0]: fill[k]=known.get(m,dec.get(m,1.0)) if m>=lo-P-50 else 1.0
            elif m<=win[-1]: fill[k]=0.0 if cand(m) else (lam_true(m) if (m&(m-1))==0 or 3**round(math.log(m,3))==m else 0.0)
        base=np.array([E[xi[float(x)]]-(fill*R(x,ms,Om)).sum() for x in S])
        A=np.array([[math.log(c)*R(x,c,Om) for x in S] for c in win])
        res=((combos@A-base)**2).sum(axis=1); b=combos[np.argmin(res)]
        for j in range(commit):
            c=win[j]
            if c>hi: break
            t=lam_true(c); isprime_c=bool(SV[c])
            # prime powers among candidates are known from earlier primes
            if t>0 and not isprime_c: dec[c]=t
            else:
                dec[c]=math.log(c)*b[j]; tot+=1; errs+=(b[j]==1)!=isprime_c
        ci+=commit
    return errs,tot
if __name__=="__main__":
    for Om in (math.pi,0.5*math.pi,0.25*math.pi): print(f"model check band {Om/math.pi:.2f} pi: max |zeros - model| = {check_model(Om):.4f}")
    for lo,hi in ((1000,1300),(5000,5300)):
        for f in (0.5,0.333,0.25,0.2,0.15,0.1):
            r=decode(lo,hi,f*math.pi)
            print(f"{lo}-{hi} odd candidates, zeros up to {f:.3f} pi n ({(G<=f*math.pi*hi).sum():5d} zeros): "+("needs more zeros than we have" if r is None else f"errors {r[0]} of {r[1]}"),flush=True)
