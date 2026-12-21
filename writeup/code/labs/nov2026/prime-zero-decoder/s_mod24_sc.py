import sys,time
from s_mod24 import *
def run_sc(lo,hi,f,correct,L_=16,step=6,U=6,lam=0.03,P=1500,amb=0.2,H=8):
    Om=f*math.pi
    if Om*(hi+24*H+10)>TOP: return None
    dec={}; errs=tot=0; cache={}; first=None; looks=0
    def Eall(x):
        if x in cache: return cache[x]
        lx=math.log(x); T=Om*x; e={}
        for d in DS:
            g=ZS[d][ZS[d]<=T]
            v=(math.pi/Om)*((1 if d==1 else 0)-2*np.cos(g*lx).sum()/math.sqrt(x))
            for q in (2,3):
                m=q
                while m<x+P:
                    if m>x-P and CH[d][m%24]!=0: v-=CH[d][m%24]*math.log(q)*R(float(x),float(m),Om)
                    m*=q
            e[d]=v
        cache[x]={c:sum(CH[d][c]*e[d] for d in DS)/8 for c in CLASSES}
        return cache[x]
    def value(c,dd):
        cl=c%24; fut=[c+24*j for j in range(U)]; xs=[c-step*i for i in range(1,L_+1)]
        m0=c-P-step*L_; m0+=(cl-m0)%24
        ms=np.arange(m0,c+P,24); fill=np.full(len(ms),3.0)
        for kk,m in enumerate(ms):
            m=int(m)
            if m<c: fill[kk]=dd[m] if m in dd else lam_true(m)
            elif m in fut: fill[kk]=0.0
        r=np.array([Eall(x)[cl]-(fill*R(float(x),ms.astype(float),Om)).sum() for x in xs])
        S=np.array([[R(float(x),float(m),Om) for m in fut] for x in xs])
        mu=3*np.ones(U); u=mu+np.linalg.solve(S.T@S+lam*np.eye(U),S.T@(r-S@mu))
        return u[0]/math.log(c)
    def kp(c):
        t=lam_true(c); return t if (t>0 and not SV[c]) else None
    def bad(c,v):
        d=dict(dec); d[c]=v; b=0.0
        for j in range(1,H+1):
            cc=c+24*j; t=kp(cc)
            if t is not None: d[cc]=t; continue
            q=value(cc,d); b+=min(abs(q),abs(q-1))**2; d[cc]=math.log(cc) if q>0.5 else 0.0
        return b
    for c in range(lo,hi+1):
        if math.gcd(c,6)!=1: continue
        t=kp(c)
        if t is not None: dec[c]=t; continue
        q=value(c,dec); g=q>0.5
        if correct and abs(q-0.5)<amb:
            looks+=1; g=bad(c,math.log(c))<bad(c,0.0)
        dec[c]=math.log(c) if g else 0.0; tot+=1
        if g!=bool(SV[c]):
            errs+=1
            if first is None: first=c
    return errs,tot,looks,first
for f in (0.0167,0.0143,0.0125):
    out=[]
    for lo,hi in ((3000,3900),(10000,10900),(30000,30900)):
        a=run_sc(lo,hi,f,False); b=run_sc(lo,hi,f,True)
        out.append(f"{lo}-{hi}: "+("needs higher zeros" if a is None else f"plain {a[0]}/{a[1]} → self-correcting {b[0]}/{b[1]} ({b[2]} look-aheads)"))
    print(f"eight sets, zeros to {f:.4f}πn | "+" | ".join(out),flush=True)
