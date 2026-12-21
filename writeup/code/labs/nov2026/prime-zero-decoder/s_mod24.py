import sys,time
from s_decode4 import *
from lreal import kron
DS=(1,-3,-4,12,8,-8,24,-24)
ZS={1:G,-4:np.loadtxt("zeros_chi4.txt")}
for d in DS:
    if d not in ZS: ZS[d]=np.loadtxt(f"zeros_d{d}.txt")
TOP=min(z[-1] for z in ZS.values())
w,k,K0=kern(0.0)
CH={d:[kron(d,m) for m in range(24)] for d in DS}        # values on residues mod 24 (primitive characters; periods divide 24)
CLASSES=[c for c in range(24) if math.gcd(c,24)==1]
def R(x,m,Om): return np.sqrt(x/m)*k(Om*x*np.log(m/x))
def run(lo,hi,f,L_,step,U,lam,P=1500):
    Om=f*math.pi
    if Om*(hi+10)>TOP: return None
    dec={}; errs=tot=0; cache={}; first=None; marg=[]
    def Eall(x):
        if x in cache: return cache[x]
        lx=math.log(x); T=Om*x; e={}
        for d in DS:
            g=ZS[d][ZS[d]<=T]
            v=(math.pi/Om)*((1 if d==1 else 0)-2*np.cos(g*lx).sum()/math.sqrt(x))
            for q in (2,3):                      # remove the known powers of 2 and 3 from every channel
                m=q
                while m<x+P:
                    if m>x-P and CH[d][m%24]!=0: v-=CH[d][m%24]*math.log(q)*R(float(x),float(m),Om)
                    m*=q
            e[d]=v
        cache[x]={c:sum(CH[d][c]*e[d] for d in DS)/8 for c in CLASSES}
        return cache[x]
    for c in range(lo,hi+1):
        if math.gcd(c,6)!=1: continue
        cl=c%24; fut=[c+24*j for j in range(U)]
        xs=[c-step*i for i in range(1,L_+1)]
        m0=c-P-step*L_; m0+=(cl-m0)%24
        ms=np.arange(m0,c+P,24); fill=np.full(len(ms),3.0)       # mean of Lambda per class member: 24/8
        for kk,m in enumerate(ms):
            m=int(m)
            if m<c: fill[kk]=dec[m] if m in dec else lam_true(m)
            elif m in fut: fill[kk]=0.0
        r=[Eall(x)[cl]-(fill*R(float(x),ms.astype(float),Om)).sum() for x in xs]
        S=np.array([[R(float(x),float(m),Om) for m in fut] for x in xs])
        mu=3*np.ones(U)
        u=mu+np.linalg.solve(S.T@S+lam*np.eye(U),S.T@(np.array(r)-S@mu))
        t=lam_true(c)
        if t>0 and not SV[c]: dec[c]=t; continue
        Lc=math.log(c); g=u[0]>0.5*Lc
        dec[c]=Lc if g else 0.0; tot+=1; marg.append(u[0]/Lc-(1 if SV[c] else 0))
        if g!=bool(SV[c]):
            errs+=1
            if first is None: first=c
    return errs,tot,float(np.std(marg)),first
if __name__=="__main__":
    print("lowest top among the eight zero sets:",round(TOP,1),flush=True)
    for f in (0.033,0.025,0.02,0.0167,0.0143):
        for lo,hi in ((3000,3900),(10000,10900),(30000,30900)):
            out=[]
            for L_,step,U,lam in ((16,6,6,0.03),(16,12,6,0.03),(32,6,6,0.03),(24,8,8,0.1)):
                r_=run(lo,hi,f,L_,step,U,lam); out.append("—" if r_ is None else f"{r_[0]}/{r_[1]} ({r_[2]:.2f})")
            print(f"zeros to {f:.4f}πn (height {f*math.pi*hi:6.0f}), {lo}-{hi}: errors (spread) for 16 samples step 6 | 16 step 12 | 32 step 6 | 24 step 8, 8 unknowns: "+" | ".join(out),flush=True)
