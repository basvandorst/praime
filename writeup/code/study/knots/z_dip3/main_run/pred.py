# Registration for the loop-181 clauses on the never-used cell x_c = 880000, from integer levels only (no prime symbol).
import json, math, numpy as np
from sympy import primerange
XC=880000; D='/home/bas/praime/writeup/code/study/knots/z_roughladder/'
G=json.load(open('decomp_G_levels.json'))
# prime counts per window, averaged over the same k sample (counts only, no symbol)
top=int(4.2*XC)+20
sieve=np.ones(top+1,bool); sieve[:2]=False
for q in range(2,int(top**0.5)+1):
    if sieve[q]: sieve[q*q::q]=False
p1=np.zeros(top+2); p1[1:]=np.cumsum(sieve & (np.arange(top+1)%4==1))
# k sample: odd squarefree in [0.95,1.05] x_c, stride 8 (same as decomp.py)
lo,hi=int(0.95*XC),int(1.05*XC); ks=[]
sf=np.ones(hi+1,bool)
for q in range(2,int(hi**0.5)+1): sf[q*q::q*q]=False
ks=np.array([k for k in range(lo|1,hi,2) if sf[k]])[::8]
A=[0.3,1.0,2.0]
def Pmean(kk,w):
    if w==3: return float(np.mean([p1[4*k]-p1[0] for k in kk]))
    a=A[w]; return float(np.mean([p1[math.ceil(k*(1+a/2))]-p1[math.ceil(k*(1-a/2))] for k in kk]))
# transfer ratios prime/31 for osm and Dro from cells A, B (mean), per window and class
rat={}
for cell in 'AB':
    lev=json.load(open(D+f'decomp_{cell}_levels.json')); pr=json.load(open(D+f'decomp_{cell}_prime.json'))
    for key in lev:
        L=lev[key];Q=pr[key]; J=np.array(L['J']+Q['J']); Pp=Q['J'][0]; u=lambda E: Pp*np.array(E)/J**2
        osm=u(L['E_osm']+Q['E_osm']); Dro=u(L['E_Dro']+Q['E_Dro'])
        rat.setdefault(key,[]).append((osm[4]/osm[1], Dro[4]/Dro[1]))
out={}
for key in G:
    L=G[key]; w=['a0.3','a1.0','a2.0','L'].index(key.split('|')[0]); cls=int(key.split('|')[1])
    kk=ks[ks%4==cls]; Pp=Pmean(kk,w)
    J=np.array(L['J']); u=lambda E: Pp*np.array(E)/J**2
    osm=u(L['E_osm']); oro=u(L['E_oro']); X=u(L['E_X']); Dro=u(L['E_Dro'])
    CR=u([sum(c) for c in L['E_CR']]); CX=u([sum(c) for c in L['E_CX']])
    tot=osm+oro+X; R=oro-Dro-CR; XR=X-CX
    r_osm=np.mean([r[0] for r in rat[key]]); r_dro=np.mean([r[1] for r in rat[key]])
    Tp=tot[1]; osmp=osm[1]*r_osm; Drop=Dro[1]*r_dro; Cp=CR[1]+CX[1]
    RXp=Tp-osmp-Drop-Cp; RX7=R[0]+XR[0]
    out[key]=dict(P=Pp, T7=tot[0], T31=tot[1], R7=R[0], XR7=XR[0], osm7=osm[0], Dro7=Dro[0], C7=CR[0]+CX[0],
                  r_osm=r_osm, r_dro=r_dro, Tp=Tp, osmp=osmp, Drop=Drop, Cp=Cp, pred_RXp=RXp, pred_ratio_RX=RXp/RX7,
                  tol_RXp=max(0.03,0.05*abs(RXp)))
    print(key, 'P %.0f  T7 %.3f T31 %.3f  R7 %.3f XR7 %.3f  pred (R+XR)_p %.3f +- %.3f  ratio %.3f'%(Pp,tot[0],tot[1],R[0],XR[0],RXp,out[key]['tol_RXp'],RXp/RX7))
json.dump(out,open('pred_G.json','w'),indent=1)
