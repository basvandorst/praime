import sys,time
from s_decode4 import *
w,k,K0=kern(0.0)
def run(lo,hi,form,P=600,f=0.25):
    Om=f*math.pi
    if Om*(hi+10)>G[-1]: return None
    def Eh(x):
        Tt=Om*x; g=G[G<=Tt]
        return (K0/Om)*(1-2*np.cos(g*math.log(x)).sum()/math.sqrt(x))
    def R(x,m): return np.sqrt(x/m)*k(Om*x*np.log(m/x))
    dec={}; errs=tot=0; Ec={}; marg=[]; first=None
    def r(x,c,unk):
        ms=np.arange(max(2,int(x)-P),int(x)+P); fill=np.ones(len(ms))
        for kk,m in enumerate(ms):
            m=int(m)
            if m<c: fill[kk]=dec[m] if m in dec else lam_true(m)
            elif m%2==0: fill[kk]=math.log(2) if (m&(m-1))==0 else 0.0
            elif m in unk: fill[kk]=0.0
        if x not in Ec: Ec[x]=Eh(float(x))
        return Ec[x]-(fill*R(float(x),ms)).sum()
    pi=math.pi
    for c in range(lo|1,hi+1,2):
        if form=="H0": a=(pi/2)*r(c-2,c,{c})
        elif form=="H2": a=(9*pi/20)*r(c-2,c,{c})-(3*pi/20)*r(c-6,c,{c})
        elif form=="H1": a=(9*pi/8)*(r(c-2,c,{c,c+4})-2*(-2/(3*pi)))+(15*pi/8)*(r(c-6,c,{c,c+4})-2*(2/(5*pi)))   # n+4 is solved for; its prior mean 2 is not needed, kept for symmetry
        elif form=="H1b": a=(9*pi/8)*r(c-2,c,{c})+(15*pi/8)*r(c-6,c,{c})      # same coefficients, the rest of the future at its mean
        t=lam_true(c)
        if t>0 and not SV[c]: dec[c]=t; continue
        L=math.log(c); g=a>0.5*L
        dec[c]=L if g else 0.0; tot+=1; marg.append(a/L-(1 if SV[c] else 0))
        if g!=bool(SV[c]):
            errs+=1
            if first is None: first=c
    return errs,tot,float(np.std(marg)),first
for form,desc in (("H2","(9π/20)·r(n−2) − (3π/20)·r(n−6)"),("H1b","(9π/8)·r(n−2) + (15π/8)·r(n−6)"),("H1","same, with n+4 as a second unknown")):
    out=[]
    for lo,hi in ((13,1000),(1000,2000),(5000,6000),(11000,12000)):
        r_=run(lo,hi,form); out.append(f"{lo}-{hi}: {r_[0]} of {r_[1]} wrong (spread {r_[2]:.2f}{', first '+str(r_[3]) if r_[3] else ''})")
    print(f"{desc:38s} | "+" | ".join(out),flush=True)
