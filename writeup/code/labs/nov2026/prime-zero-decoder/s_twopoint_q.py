import sys,time
from s_mod24 import *
ZX4=ZS[-4]
def run_q(lo,hi,q,P=None):
    """two-point closed formula for the classes mod q (q = 4: zeta and chi_-4; q = 24: the eight sets), zeros to pi n / (2 q)"""
    Om=math.pi/(2*q); P=P or 30*int(math.pi/Om)
    if Om*(hi+10)>TOP: return None
    dec={}; errs=tot=0; cache={}; first=None; marg=[]
    mean=2.0 if q==4 else 3.0
    def Ecl(x,cl):
        if x not in cache:
            lx=math.log(x); T=Om*x; e={}
            for d in (DS if q==24 else (1,-4)):
                g=ZS[d][ZS[d]<=T]
                v=(math.pi/Om)*((1 if d==1 else 0)-2*np.cos(g*lx).sum()/math.sqrt(x))
                for pp in ((2,3) if q==24 else (2,)):
                    m=pp
                    while m<x+P:
                        if m>x-P and CH[d][m%24]!=0: v-=CH[d][m%24]*math.log(pp)*R(float(x),float(m),Om)
                        m*=pp
                e[d]=v
            if q==24: cache[x]={c:sum(CH[d][c]*e[d] for d in DS)/8 for c in CLASSES}
            else: cache[x]={1:0.5*(e[1]+e[-4]),3:0.5*(e[1]-e[-4])}
        return cache[x][cl]
    for c in range(lo,hi+1):
        if (q==24 and math.gcd(c,6)!=1) or (q==4 and c%2==0): continue
        cl=c%q
        def r(x):
            m0=max(cl if cl else q,c-P-4*q); m0+=(cl-m0)%q
            ms=np.arange(m0,c+P,q); fill=np.full(len(ms),mean)
            for kk,m in enumerate(ms):
                m=int(m)
                if m<c: fill[kk]=dec[m] if m in dec else lam_true(m)
                elif m==c or m==c+2*q: fill[kk]=0.0
            return Ecl(x,cl)-(fill*R(float(x),ms.astype(float),Om)).sum()
        a=(9*math.pi/8)*r(c-q)+(15*math.pi/8)*r(c-3*q)
        t=lam_true(c)
        if t>0 and not SV[c]: dec[c]=t; continue
        Lc=math.log(c); g=a>0.5*Lc
        dec[c]=Lc if g else 0.0; tot+=1; marg.append(a/Lc-(1 if SV[c] else 0))
        if g!=bool(SV[c]):
            errs+=1
            if first is None: first=c
    return errs,tot,float(np.std(marg)),first
for q in (4,24):
    out=[]
    for lo,hi in ((3000,3900),(10000,10900),(30000,30900)):
        r_=run_q(lo,hi,q); out.append(f"{lo}-{hi}: "+("needs higher zeros" if r_ is None else f"{r_[0]}/{r_[1]} wrong, spread {r_[2]:.2f}"+(f", first {r_[3]}" if r_[3] else "")))
    print(f"q = {q}: a(n) = (9π/8)·r(n − {q}) + (15π/8)·r(n − {3*q}), zeros to πn/{2*q} | "+" | ".join(out),flush=True)
