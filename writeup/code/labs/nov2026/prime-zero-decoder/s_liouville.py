import sys,time
from s_decode4 import *
CO=np.loadtxt("lam_coef.txt"); GG=CO[:,0]; CC=CO[:,1]+1j*CO[:,2]
ZH=-1.4603545088095868
w,k,K0=kern(0.0)
def big_omega(n):
    c=0
    for q in PR:
        q=int(q)
        if q*q>n: break
        while n%q==0: n//=q; c+=1
    return c+(1 if n>1 else 0)
LAMB={}
def lio(n):
    if n not in LAMB: LAMB[n]=-1 if big_omega(n)%2 else 1
    return LAMB[n]
def R(x,m,Om): return np.sqrt(x/m)*k(Om*x*np.log(m/x))
def E(x,Om):
    T=Om*x; m=GG<=T
    return (math.pi/Om)*(1/(2*ZH*math.sqrt(x))+2*np.real((CC[m]*np.exp(1j*GG[m]*math.log(x))).sum())/math.sqrt(x))
def check(Om,x0):
    ms=np.arange(1,400000,dtype=float); L=np.array([lio(int(m)) for m in ms])
    return [round(E(x,Om)-(L*R(x,ms,Om)).sum(),3) for x in (x0,x0+0.5,x0+7)],[round(E(x,Om),3) for x in (x0,x0+0.5,x0+7)]
def run(lo,hi,f,L_,U,lam,P=600):
    Om=f*math.pi
    if Om*(hi+10)>GG[-1]: return None
    dec={}; errs=tot=0; Ec={}; first=None
    for c in range(lo|1,hi+1,2):
        fut=[c+2*j for j in range(U)]
        xs=[c-d for d in range(1,L_+1)]
        ms=np.arange(max(1,c-P-L_),c+P); fill=np.zeros(len(ms))
        for kk,m in enumerate(ms):
            m=int(m)
            if m<c: fill[kk]=dec[m] if m in dec else lio(m)
            elif m%2==0:
                h=m
                sgn=1
                while h%2==0: h//=2; sgn=-sgn
                fill[kk]=sgn*(dec[h] if h in dec else lio(h)) if h<c else 0.0      # even numbers: known through their odd part when that is already decided
            # undecided odd numbers: mean 0
        r=[]
        for x in xs:
            if x not in Ec: Ec[x]=E(float(x),Om)
            r.append(Ec[x]-(fill*R(float(x),ms.astype(float),Om)).sum())
        S=np.array([[R(float(x),float(m),Om) for m in fut] for x in xs])
        u=np.linalg.solve(S.T@S+lam*np.eye(U),S.T@np.array(r))
        g=1 if u[0]>0 else -1
        dec[c]=g; tot+=1
        if g!=lio(c):
            errs+=1
            if first is None: first=c
    return errs,tot,first
if __name__=="__main__":
    print("model check at band 0.25π near 1500 (difference, value):",check(0.25*math.pi,1500.0),flush=True)
    for f in (0.5,0.4,0.333,0.25,0.2):
        out=[]
        for lo,hi in ((300,900),(900,1050),(1500,2100)):
            r_=run(lo,hi,f,16,6,0.03)
            out.append(f"{lo}-{hi}: "+("needs higher zeros" if r_ is None else f"{r_[0]}/{r_[1]} wrong"+(f" (first {r_[2]})" if r_[2] else "")))
        print(f"factor parity from zeros up to {f:.3f}πn | "+" | ".join(out),flush=True)
