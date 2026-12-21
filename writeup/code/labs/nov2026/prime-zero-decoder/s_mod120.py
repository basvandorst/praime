import sys,time
from s_decode4 import *
from l120 import chi_val,REAL
raw=np.load("zeros120.npy",allow_pickle=True).item()
ZS={}
for d in REAL:
    for kk in range(4):
        if d==1 and kk==0: z=G[G<=600]; z=np.concatenate([-z[::-1],z])
        elif kk==3: z=-raw[f"{d},1"][::-1]
        elif kk==1: z=raw[f"{d},1"]
        else:
            z=raw[f"{d},{kk}"]; z=np.concatenate([-z[::-1],z])        # real characters: symmetric
        ZS[(d,kk)]=z
TOP=520.0
CHARS=list(ZS.keys())
CH={c:np.array([chi_val(c[0],c[1],m) for m in range(120)],dtype=complex) for c in CHARS}
CLASSES=[c for c in range(120) if math.gcd(c,120)==1]
w,k,K0=kern(0.0)
def R(x,m,Om): return np.sqrt(x/m)*k(Om*x*np.log(m/x))
def run(lo,hi,f,L_,step,U,lam,Pc=30):
    Om=f*math.pi; P=int(Pc*math.pi/Om)
    if Om*(hi+10)>TOP: return None
    dec={}; errs=tot=0; cache={}; first=None; marg=[]
    def Eall(x):
        if x in cache: return cache[x]
        lx=math.log(x); T=Om*x; ev={}
        for c in CHARS:
            z=ZS[c]; g=z[np.abs(z)<=T]
            v=(math.pi/Om)*((1 if c==(1,0) else 0)-np.exp(1j*g*lx).sum()/math.sqrt(x))
            for q in (2,3,5):
                m=q
                while m<x+P:
                    cv=chi_val(c[0],c[1],m)
                    if m>x-P and cv!=0: v-=cv*math.log(q)*R(float(x),float(m),Om)
                    m*=q
            ev[c]=v
        cache[x]={cl:sum(np.conj(CH[c][cl])*ev[c] for c in CHARS).real/32 for cl in CLASSES}
        return cache[x]
    for c in range(lo,hi+1):
        if math.gcd(c,30)!=1: continue
        cl=c%120; fut=[c+120*j for j in range(U)]
        xs=[c-step*i for i in range(1,L_+1)]
        m0=max(cl,c-P-step*L_); m0+=(cl-m0)%120
        ms=np.arange(m0,c+P,120); fill=np.full(len(ms),3.75)
        for kk_,m in enumerate(ms):
            m=int(m)
            if m<c: fill[kk_]=dec[m] if m in dec else lam_true(m)
            elif m in fut: fill[kk_]=0.0
        r=[Eall(x)[cl]-(fill*R(float(x),ms.astype(float),Om)).sum() for x in xs]
        S=np.array([[R(float(x),float(m),Om) for m in fut] for x in xs])
        mu=3.75*np.ones(U)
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
    nz=sum(len(z) for z in ZS.values())//2
    print("32 characters; zeros with 0 < |gamma| <= 520 in total (one per conjugate pair):",nz,flush=True)
    for f in (0.0067,0.005,0.004,0.0033):
        for lo,hi in ((10000,10600),(30000,30600),(100000,100600)):
            out=[]
            for L_,step,U,lam in ((16,30,6,0.03),(16,60,6,0.03),(24,30,8,0.1)):
                r_=run(lo,hi,f,L_,step,U,lam); out.append("—" if r_ is None else f"{r_[0]}/{r_[1]} ({r_[2]:.2f})")
            print(f"zeros to {f:.4f}πn (height {f*math.pi*hi:5.0f}), {lo}-{hi}: "+" | ".join(out),flush=True)
