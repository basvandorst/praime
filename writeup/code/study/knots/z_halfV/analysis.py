import math, numpy as np, sys
from sympy import mobius
d=np.load('cell8.npz'); S=d['S'].astype(np.float32); P=d['P']; SG=d['SG'].astype(np.int16); Q=d['Q']; N=int(d['N']); xc=float(d['xc']); NG=int(d['NG'])
NMAX=len(S)-1; T=S*S-P.astype(np.float32); T[0]=0; del S
Pf=P.astype(np.float32); issq=(T==Pf*(Pf-1)); issq[0]=False; del Pf   # core-1: S = P
osf=np.ones(NMAX+1,dtype=bool); osf[0]=False; osf[0::2]=False
for dd in range(2,int(math.isqrt(NMAX))+1): osf[dd*dd::dd*dd]=False
Phi=lambda x: x**4*np.exp(-x*x/2)
def Phihat(xi):
    z=2*math.pi*np.asarray(xi,float); return math.sqrt(2*math.pi)*np.exp(-z*z/2)*(z**4-6*z*z+3)
W2=N*(N-1)/xc; K0=-2.00
print('N=%d xc=%.1f (N-1)/xc=%.5f W2=%.3f'%(N,xc,(N-1)/xc,W2))
# ---- block bootstrap machinery (16 prime groups, n <= NG)
rng=np.random.default_rng(7); B=400
Pg=np.zeros((16,NG+1),dtype=np.int16); import gc; gc.collect(); 
for g in range(16):
    Pg[g,:]=int(np.sum(np.arange(len(Q))%16==g))
    for p in Q[np.arange(len(Q))%16==g]: Pg[g,int(p)::int(p)]-=1
mult=rng.multinomial(16,[1/16]*16,size=B)   # m_g per resample
def boot_stat(mask,weights=None):
    idx=np.nonzero(mask)[0]; idx=idx[idx<=NG]; out=np.zeros(B)
    for c0 in range(0,len(idx),150_000):
        ii=idx[c0:c0+150_000]; w=np.ones(len(ii)) if weights is None else weights[ii]
        sg=SG[:,ii].astype(np.float32); pg=Pg[:,ii].astype(np.float32)
        for b in range(B):
            m=mult[b].astype(np.float32); Sb=m@sg; Pb=(m*m)@pg
            out[b]+=float((w*(Sb*Sb-Pb).astype(np.float64)).sum())
        del sg,pg
    return out
# ---- profile V(r)
edges=np.exp(np.linspace(math.log(0.02),math.log(250),41))
idx_all=np.arange(NMAX+1)
import os
print('\nprofile V(r) odd squarefree k: bin, V, s.e.(k-spread), s.e.(block boot), n_k')
prof=[]
for i in (range(40) if not os.path.exists('profile.npy') else []):
    lo_=int(edges[i]*xc); hi_=min(int(edges[i+1]*xc),NMAX)
    m=np.zeros(NMAX+1,dtype=bool); m[lo_:hi_+1]=osf[lo_:hi_+1]&(P[lo_:hi_+1]>0)
    m[hi_+1:]=False
    v=T[m]/P[m].astype(np.float64); V=v.mean(); se1=v.std()/math.sqrt(len(v))
    se2=float('nan')
    if edges[i+1]*xc<=NG:
        bs=boot_stat(m); se2=bs.std()/P[m].sum()
    prof.append((edges[i],edges[i+1],V,se1,se2,len(v)))
    print('[%7.3f,%7.3f) %8.4f +- %6.4f (boot %6.4f) n=%7d'%(edges[i],edges[i+1],V,se1,se2,len(v)))
np.save('profile.npy',np.array(prof))
# ---- F(lambda), D(lambda), closure

lams=[0.5,0.75,1.0,1.5,2.0,3.0,4.0,6.0]; Fv={}; Sv={}; Denv={}
for lam in lams:
    M=lam*xc; top=min(int(8*M)+1,NMAX); Den=0.0; F=0.0
    for c0 in range(0,top+1,1_000_000):
        c1=min(c0+1_000_000,top+1); nn=np.arange(c0,c1,dtype=np.float64); wk=Phi(nn/M); os_=osf[c0:c1]
        Den+=wk[os_].sum(); F+=(wk[os_]*T[c0:c1][os_].astype(np.float64)).sum()
    F/=Den*W2; seF=float('nan')
    if top<=NG:
        mk=np.zeros(NMAX+1,dtype=bool); mk[:top+1]=osf[:top+1]; wfull=np.zeros(NG+1,dtype=np.float32); wfull[:top+1]=Phi(np.arange(top+1,dtype=np.float64)/M).astype(np.float32)
        seF=boot_stat(mk,wfull).std()/Den/W2; del mk,wfull
    Fv[lam]=F; Sv[lam]=seF; Denv[lam]=Den
del SG,Pg,mult; import gc; gc.collect()
print('\n%6s %9s %8s | %9s %9s %9s | %9s %9s %5s'%('lam','F','se','D','kern(data)','F-D-K0','F_-','F_+','amax'))
rows=[]
for lam in lams:
    M=lam*xc; Den=Denv[lam]; F=Fv[lam]; seF=Sv[lam]
    D=0.0; kern=0.0; amax=0
    for a in range(1,61,2):
        mu=int(mobius(a))
        if mu==0: continue
        L=M/a/a; nmax=int(1.25*xc*xc/L)+1
        if nmax>NMAX: break
        amax=a
        full=0.0; sqv=0.0; CH=500_000
        for c0 in range(0,nmax+1,CH):
            c1=min(c0+CH,nmax+1); nn=np.arange(c0,c1,dtype=np.float64); Tc=T[c0:c1].astype(np.float64); sqc=issq[c0:c1]; odd=(np.arange(c0,c1)%2==1)
            w=Phihat(L*nn/xc/xc); wo=Phihat(L*nn/(2*xc*xc))
            full+=(w*Tc).sum()-(wo*Tc)[odd].sum(); sqv+=(w*Tc)[sqc].sum()-(wo*Tc)[odd&sqc].sum()
        full*=2*(L/(4*xc)); sqv*=2*(L/(4*xc))
        jj=np.arange(1,int(math.sqrt(8*L))+2,2,dtype=float); mfa=Phi(a*a*jj*jj/M).sum()*N*(N-1)
        D+=mu*(full-sqv); kern+=mu*(sqv-mfa)
    D/=Den*W2; kern/=Den*W2
    print('%6.2f %9.4f %8.4f | %9.4f %9.4f %9.4f | %9.4f %9.4f %5d'%(lam,F,seF,D,kern,F-D-K0,(F-D)/2,(F+D)/2,amax),flush=True)
    rows.append((lam,F,seF,D,kern,amax))
np.save('F_rows.npy',np.array(rows))
