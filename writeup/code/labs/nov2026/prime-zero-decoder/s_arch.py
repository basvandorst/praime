import sys,time
from s_decode4 import *
w,k,K0=kern(0.0)
def C(x,Om):
    T=Om*x; L=math.log(x)
    return (math.pi/2-math.log(T/(2*math.pi))*math.sin(T*L))/(Om*math.sqrt(x)*L)
def model_check(f,x0,corr):
    Om=f*math.pi; ms=np.arange(2,2_000_000,dtype=np.float64)
    Lm=np.zeros(len(ms))
    for q in PR[PR<2_000_000]:
        q=int(q); v=q
        while v<2_000_000: Lm[v-2]=math.log(q); v*=q
    res=[]
    for x in np.arange(x0,x0+40,1.0):
        T=Om*x; g=G[G<=T]
        e=(math.pi/Om)*(1-2*np.cos(g*math.log(x)).sum()/math.sqrt(x))
        mod=(Lm*np.sqrt(x/ms)*k(Om*x*np.log(ms/x))).sum()+(C(x,Om) if corr else 0)
        res.append(e-mod)
    return float(np.sqrt(np.mean(np.square(res))))
def run(lo,hi,f,offs,U,lam,corr,P=600):
    Om=f*math.pi
    if Om*(hi+10)>G[-1]: return None
    def Eh(x):
        Tt=Om*x; g=G[G<=Tt]
        return (K0/Om)*(1-2*np.cos(g*math.log(x)).sum()/math.sqrt(x))-(C(x,Om) if corr else 0)
    def R(x,m): return np.sqrt(x/m)*k(Om*x*np.log(m/x))
    dec={}; errs=tot=0; Ec={}; first=None; marg=[]
    for c in range(lo|1,hi+1,2):
        xs=[c-d for d in offs if c-d>=3]; fut=[c+2*j for j in range(U)]
        ms=np.arange(max(2,c-P-int(max(offs))),c+P); fill=np.ones(len(ms))
        for kk,m in enumerate(ms):
            m=int(m)
            if m<c: fill[kk]=dec[m] if m in dec else lam_true(m)
            elif m%2==0: fill[kk]=math.log(2) if (m&(m-1))==0 else 0.0
            elif m<c+2*U: fill[kk]=0.0
        r=[]
        for x in xs:
            if x not in Ec: Ec[x]=Eh(float(x))
            r.append(Ec[x]-(fill*R(float(x),ms)).sum())
        S=np.array([[R(float(x),float(m)) for m in fut] for x in xs])
        mu=2*np.ones(U)
        u=mu+np.linalg.solve(S.T@S+lam*np.eye(U),S.T@(np.array(r)-S@mu))
        t=lam_true(c)
        if t>0 and not SV[c]: dec[c]=t; continue
        L=math.log(c); g_=u[0]>0.5*L
        dec[c]=L if g_ else 0.0; tot+=1; marg.append(u[0]/L-(1 if SV[c] else 0))
        if g_!=bool(SV[c]):
            errs+=1
            if first is None: first=c
    return errs,tot,float(np.std(marg)),first
if __name__=="__main__":
    for f,x0 in ((0.2,300),(0.2,5000),(0.1,5000)):
        print(f"model error (rms over 40 points) at band {f}π near {x0}: without the term {model_check(f,x0,False):.4f}, with it {model_check(f,x0,True):.4f}",flush=True)
    offs=list(range(1,17))
    for f in (0.2,0.167,0.15,0.135,0.125):
        out=[]
        for lo,hi in ((20,600),(600,3000),(3000,6000),(9000,12000)):
            a=run(lo,hi,f,offs,6,0.03,False); b=run(lo,hi,f,offs,6,0.03,True)
            out.append(f"{lo}-{hi}: {a[0]}/{a[1]} → {b[0]}/{b[1]} (spread {a[2]:.2f} → {b[2]:.2f})")
        print(f"zeros to {f:.3f}πn, errors without → with the term | "+" | ".join(out),flush=True)
