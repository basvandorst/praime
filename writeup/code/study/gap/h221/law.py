#!/usr/bin/env python3
"""h221: is |B_run| = C ell^p scale-free?  Fit on 1e7-1e10, predict 1e11 (held out)."""
import numpy as np, json, math
tags=['r1e7.npz','r1e8.npz','r1e9.npz','r1e10.npz','r1e11.npz']
D={}
for t in tags:
    d=np.load(t); Yc,X,nY,K0,lnK0,Y13,seed=d['meta']
    g=Yc/(X+1.0)**3
    D[t]=dict(Y=Yc,g=g,K0=K0,own=d['r_owner'].astype(int),nY=int(nY),
              B=np.abs(d['r_Br']),ell=d['r_ell'],Q=d['r_Q_in'],np_=d['r_npass'])
out={}
# two-variable fit on the four training scales
tr=tags[:4]
y=np.concatenate([np.log(np.maximum(D[t]['B'],1e-12)) for t in tr])
le=np.concatenate([np.log(D[t]['ell']) for t in tr])
lg=np.concatenate([np.full(D[t]['B'].size, math.log(1.0/D[t]['g'])) for t in tr])
A=np.vstack([le,lg,np.ones_like(le)]).T
coef,_,_,_=np.linalg.lstsq(A,y,rcond=None)
out['fit_logB_on_logell_loginvgamma']=dict(p_ell=round(float(coef[0]),4),
    q_invgamma=round(float(coef[1]),4), c=round(float(coef[2]),4))
# scale-free fit: log B = p log ell + c
A2=np.vstack([le,np.ones_like(le)]).T
c2,_,_,_=np.linalg.lstsq(A2,y,rcond=None)
p,C=float(c2[0]),math.exp(float(c2[1]))
out['scalefree_fit']=dict(p=round(p,4), C=round(C,4))
# aggregate law: sum|B| vs sum ell^p, per scale, with the held-out prediction
for t in tags:
    B,ell,own,nY=D[t]['B'],D[t]['ell'],D[t]['own'],D[t]['nY']
    pred=C*ell**p
    perY=np.array([[B[own==i].sum(),pred[own==i].sum()] for i in range(nY)])
    ratio=perY[:,0]/perY[:,1]
    # binned E|B| vs ell
    bins=[1,2,4,8,16,32,64,128,256,512,2048,10**9]; prof=[]
    for lo,hi in zip(bins[:-1],bins[1:]):
        m=(ell>=lo)&(ell<hi)
        if m.sum()>20: prof.append([lo,int(m.sum()),round(float(B[m].mean()),4),
                                    round(float((B[m]/ell[m]**(1/3)).mean()),4)])
    out[t]=dict(Y=D[t]['Y'],
        sumB_over_sumpred=[round(float(ratio.mean()),4),round(float(ratio.std(ddof=1)/math.sqrt(nY)),4)],
        mean_B_over_ell13=round(float((B/ell**(1/3)).mean()),4),
        sumB_over_sum_ell13=round(float(B.sum()/ (ell**(1/3)).sum()),4),
        sum_ell13_over_Y13=round(float((ell**(1/3)).sum()/nY/D[t]['Y']**(1/3)),5),
        profile_lo_n_EB_EBoverell13=prof)
json.dump(out,open('law.json','w'),indent=1); print(json.dumps(out,indent=1))
