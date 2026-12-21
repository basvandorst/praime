import sys,time
from s_decode4 import *
w,k,K0=kern(0.0)
MMAX=1_500_000
MS=np.arange(2,MMAX,dtype=np.float64); LM=np.zeros(len(MS))
for q in PR[PR<MMAX]:
    q=int(q); v=q
    while v<MMAX: LM[v-2]=math.log(q); v*=q
def run(lo,hi,f,L_,U,lam,exact,P=600):
    Om=f*math.pi
    if not exact and Om*(hi+10)>G[-1]: return None
    def Eh(x):
        if exact: return float((LM*np.sqrt(x/MS)*k(Om*x*np.log(MS/x))).sum())
        Tt=Om*x; g=G[G<=Tt]
        return (K0/Om)*(1-2*np.cos(g*math.log(x)).sum()/math.sqrt(x))
    def R(x,m): return np.sqrt(x/m)*k(Om*x*np.log(m/x))
    dec={}; errs=tot=0; Ec={}; first=None; marg=[]
    for c in range(lo|1,hi+1,2):
        xs=[c-d for d in range(1,L_+1)]; fut=[c+2*j for j in range(U)]
        ms=np.arange(max(2,c-P-L_),c+P); fill=np.ones(len(ms))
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
        mu=2*np.ones(U); u=mu+np.linalg.solve(S.T@S+lam*np.eye(U),S.T@(np.array(r)-S@mu))
        t=lam_true(c)
        if t>0 and not SV[c]: dec[c]=t; continue
        L=math.log(c); g_=u[0]>0.5*L
        dec[c]=L if g_ else 0.0; tot+=1; marg.append(u[0]/L-(1 if SV[c] else 0))
        if g_!=bool(SV[c]):
            errs+=1
            if first is None: first=c
    return errs,tot,float(np.std(marg))
for f in (0.2,0.167,0.143,0.125,0.1,0.08):
    out=[]
    for L_,U,lam in ((16,6,0.03),(40,12,0.003),(60,20,0.0003)):
        a=run(5000,5400,f,L_,U,lam,False); b=run(5000,5400,f,L_,U,lam,True)
        out.append(f"{L_} samples/{U} unknowns/ridge {lam}: zeros {('—' if a is None else str(a[0])+' ('+format(a[2],'.2f')+')')} | exact {b[0]} ({b[2]:.2f})")
    print(f"band {f:.3f}πn, 5000-5400, errors of 200 (spread) | "+" || ".join(out),flush=True)
