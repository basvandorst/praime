import sys,time
from s_decode4 import *
GX=np.loadtxt("zeros_chi4.txt")
w,k,K0=kern(0.0)
chi=lambda m:(0,1,0,-1)[m%4]
def Ez(x,Om):
    T=Om*x; g=G[G<=T]; return (math.pi/Om)*(1-2*np.cos(g*math.log(x)).sum()/math.sqrt(x))
def Ex(x,Om):
    T=Om*x; g=GX[GX<=T]; return (math.pi/Om)*(-2*np.cos(g*math.log(x)).sum()/math.sqrt(x))
def R(x,m,Om): return np.sqrt(x/m)*k(Om*x*np.log(m/x))
def check(Om,x0=3000.0):
    ms=np.arange(2,300000); L=np.array([lam_true(int(m)) for m in ms]); C=np.array([chi(int(m)) for m in ms])
    return max(abs(Ex(x,Om)-(C*L*R(x,ms,Om)).sum()) for x in (x0,x0+0.5,x0+7))
def run(lo,hi,f,L_,U,lam,mode,P=800):
    Om=f*math.pi
    if Om*(hi+10)>min(G[-1],GX[-1]): return None
    dec={}; errs=tot=0; cache={}; first=None; marg=[]
    def Eclass(x,cl):
        if x not in cache:
            ez=Ez(float(x),Om); ex=Ex(float(x),Om)
            # remove the powers of 2 from the zeta channel (known, and chi vanishes on them)
            q=2
            while q<x+P:
                if q>x-P: ez-=math.log(2)*R(float(x),float(q),Om)
                q*=2
            cache[x]=(0.5*(ez+ex),0.5*(ez-ex))
        return cache[x][0 if cl==1 else 1]
    for c in range(lo|1,hi+1,2):
        cl=c%4; step=4 if mode=="class" else 2
        fut=[c+step*j for j in range(U)]
        xs=[c-d for d in range(1,L_+1)]
        if mode=="class": ms=np.arange(c-P-L_+((cl-(c-P-L_))%4),c+P,4)
        else: ms=np.arange((c-P-L_)|1,c+P,2)
        fill=np.full(len(ms),2.0)                      # mean of Lambda per candidate: 2 on odd numbers; per class of spacing 4 it is also 2 (half the mass on half the points)... see note
        if mode=="class": fill[:]=2.0
        for kk,m in enumerate(ms):
            m=int(m)
            if m<c: fill[kk]=dec[m] if m in dec else lam_true(m)
            elif m in fut: fill[kk]=0.0
        r=[]
        for x in xs:
            e=Eclass(x,cl) if mode=="class" else (Eclass(x,1)+Eclass(x,3))
            r.append(e-(fill*R(float(x),ms.astype(float),Om)).sum())
        S=np.array([[R(float(x),float(m),Om) for m in fut] for x in xs])
        mu=2*np.ones(U)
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
    print("model check for the chi channel at band 0.2π and 0.1π:",round(check(0.2*math.pi),4),round(check(0.1*math.pi),4),flush=True)
    for f in (0.2,0.125,0.1,0.083):
        for lo,hi in ((3000,3600),(8000,8600),(20000,20600)):
            out=[]
            for mode,L_,U,lam in (("all",16,6,0.03),("class",16,6,0.03),("class",32,6,0.03),("class",32,8,0.1)):
                r_=run(lo,hi,f,L_,U,lam,mode)
                out.append("—" if r_ is None else f"{r_[0]}/{r_[1]} ({r_[2]:.2f})")
            print(f"zeros to {f:.3f}πn, {lo}-{hi}: zeta only (16 samples) {out[0]} | both channels by class: 16 samples {out[1]}, 32 samples {out[2]}, 32 samples 8 unknowns {out[3]}",flush=True)
