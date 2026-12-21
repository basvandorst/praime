import sys,time
from s_decode4 import *
w,k,K0=kern(0.0)
def make(f,L_=16,U=6,lam=0.03,P=600):
    Om=f*math.pi; Ec={}
    def Eh(x):
        if x not in Ec:
            Tt=Om*x; g=G[G<=Tt]; Ec[x]=(K0/Om)*(1-2*np.cos(g*math.log(x)).sum()/math.sqrt(x))
        return Ec[x]
    def R(x,m): return np.sqrt(x/m)*k(Om*x*np.log(m/x))
    def value(c,dec):
        xs=[c-d for d in range(1,L_+1)]; fut=[c+2*j for j in range(U)]
        ms=np.arange(max(2,c-P-L_),c+P); fill=np.ones(len(ms))
        for kk,m in enumerate(ms):
            m=int(m)
            if m<c: fill[kk]=dec[m] if m in dec else lam_true(m)
            elif m%2==0: fill[kk]=math.log(2) if (m&(m-1))==0 else 0.0
            elif m<c+2*U: fill[kk]=0.0
        r=np.array([Eh(x)-(fill*R(float(x),ms)).sum() for x in xs])
        S=np.array([[R(float(x),float(m)) for m in fut] for x in xs])
        mu=2*np.ones(U); u=mu+np.linalg.solve(S.T@S+lam*np.eye(U),S.T@(r-S@mu))
        return u[0]/math.log(c)
    return value
def known_power(c):
    t=lam_true(c); return t if (t>0 and not SV[c]) else None
def run(lo,hi,f,amb=0.2,H=10,correct=True):
    if f*math.pi*(hi+2*H+40)>G[-1]: return None
    value=make(f); dec={}; errs=tot=0; branched=0; first=None
    def badness(c0,dec0,steps):
        d=dict(dec0); b=0.0; c=c0
        for _ in range(steps):
            kp=known_power(c)
            if kp is not None: d[c]=kp
            else:
                q=value(c,d); b+=min(abs(q),abs(q-1))**2; d[c]=math.log(c) if q>0.5 else 0.0
            c+=2
        return b
    for c in range(lo|1,hi+1,2):
        kp=known_power(c)
        if kp is not None: dec[c]=kp; continue
        q=value(c,dec); g=q>0.5
        if correct and abs(q-0.5)<amb:
            branched+=1
            d1=dict(dec); d1[c]=math.log(c); d0=dict(dec); d0[c]=0.0
            b1=badness(c+2,d1,H); b0=badness(c+2,d0,H)
            g=b1<b0
        dec[c]=math.log(c) if g else 0.0; tot+=1
        if g!=bool(SV[c]):
            errs+=1
            if first is None: first=c
        for old in [m for m in dec if m<c-900]: del dec[old]
    return errs,tot,branched,first
if __name__=="__main__":
    for f in (0.167,0.143,0.125,0.111):
        out=[]
        for lo,hi in ((700,3000),(5000,7000),(11000,13000)):
            a=run(lo,hi,f,correct=False); b=run(lo,hi,f,correct=True)
            out.append(f"{lo}-{hi}: "+("needs higher zeros" if a is None else f"plain {a[0]}/{a[1]} → self-correcting {b[0]}/{b[1]} ({b[2]} look-aheads{', first '+str(b[3]) if b[3] else ''})"))
        print(f"zeros to {f:.3f}πn | "+" | ".join(out),flush=True)
