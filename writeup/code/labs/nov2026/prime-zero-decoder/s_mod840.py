import sys,time,pickle
from s_decode4 import *
from l840 import chi_val,CHARS,is_real,conj
raw={}
for i in range(3): raw.update(pickle.load(open(f"zeros840_{i}.pkl","rb")))
TOP=80.0; ZS={}
for c in CHARS:
    if c==(1,0,0,0): z=G[G<=TOP]; z=np.concatenate([-z[::-1],z])
    elif is_real(c): z=raw[c]; z=np.concatenate([-z[::-1],z])
    elif c in raw: z=raw[c]
    else: z=-raw[conj(c)][::-1]
    ZS[c]=z
Q=840
CH={c:np.array([chi_val(c,m) for m in range(Q)],dtype=complex) for c in CHARS}
CLASSES=[a for a in range(Q) if math.gcd(a,Q)==1]
CHM=np.array([CH[c] for c in CHARS])                      # 192 x 840
w,k,K0=kern(0.0)
def R(x,m,Om): return np.sqrt(x/m)*k(Om*x*np.log(m/x))
MEAN=Q/len(CLASSES)
def run(lo,hi,f,L_,step,U,lam,Pc=30):
    Om=f*math.pi; P=int(Pc/f)
    if Om*(hi+10)>TOP: return None
    dec={}; errs=tot=0; cache={}; first=None; marg=[]; used=0
    def Eall(x):
        if x in cache: return cache[x]
        lx=math.log(x); T=Om*x; ev=np.zeros(len(CHARS),dtype=complex)
        for i,c in enumerate(CHARS):
            z=ZS[c]; g=z[np.abs(z)<=T]
            v=(math.pi/Om)*((1 if c==(1,0,0,0) else 0)-np.exp(1j*g*lx).sum()/math.sqrt(x))
            ev[i]=v
        for q in (2,3,5,7):
            m=q
            while m<x+P:
                if m>max(2,x-P): ev-=np.array([chi_val(c,m) for c in CHARS])*math.log(q)*R(float(x),float(m),Om)
                m*=q
        cache[x]=(np.conj(CHM).T@ev).real/len(CHARS)       # value for every residue mod 840
        return cache[x]
    for c in range(lo,hi+1):
        if math.gcd(c,210)!=1: continue
        cl=c%Q; fut=[c+Q*j for j in range(U)]
        xs=[c-step*i for i in range(1,L_+1)]
        m0=max(cl,c-P-step*L_); m0+=(cl-m0)%Q
        ms=np.arange(m0,c+P,Q); fill=np.full(len(ms),MEAN)
        for kk_,m in enumerate(ms):
            m=int(m)
            if m<c: fill[kk_]=dec[m] if m in dec else lam_true(m)
            elif m in fut: fill[kk_]=0.0
        r=[Eall(x)[cl]-(fill*R(float(x),ms.astype(float),Om)).sum() for x in xs]
        S=np.array([[R(float(x),float(m),Om) for m in fut] for x in xs])
        mu=MEAN*np.ones(U)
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
    for f,lo,hi in ((0.0008,30000,30500),(0.0006,30000,30500),(0.0006,40000,40500),(0.0005,40000,40500),(0.0005,50000,50500),(0.0004,60000,60500)):
        t0=time.time(); out=[]
        for L_,step,U,lam in ((16,210,6,0.03),(16,420,6,0.03)):
            r_=run(lo,hi,f,L_,step,U,lam); out.append("—" if r_ is None else f"{r_[0]}/{r_[1]} wrong (spread {r_[2]:.2f})")
        T=f*math.pi*hi; nz=sum(int((np.abs(z)<=T).sum()) for z in ZS.values())//2
        print(f"mod 840, zeros to {f:.4f}πn = height {T:4.0f} ({nz} zeros over 192 functions), {lo}-{hi}: "+" | ".join(out)+f"  [{time.time()-t0:.0f}s]",flush=True)
