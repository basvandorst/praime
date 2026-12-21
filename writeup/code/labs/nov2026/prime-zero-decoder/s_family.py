import sys
from fractions import Fraction as F
from s_decode4 import *
w,k,K0=kern(0.0)
def coeffs(M):
    """first row of the inverse of C[i][j] = (-1)^(i+j) * 2/(pi*(2(i+j)+1)); returned as rationals times pi"""
    A=[[F((-1)**(i+j)*2,2*(i+j)+1) for j in range(M)] for i in range(M)]
    # solve A^T c = e0  (we want c with sum_i c_i * A[i][j] = delta_j0)
    n=M; aug=[[A[i][j] for i in range(n)]+[F(1 if j==0 else 0)] for j in range(n)]
    for i in range(n):
        p=next(r for r in range(i,n) if aug[r][i]!=0); aug[i],aug[p]=aug[p],aug[i]
        for r in range(n):
            if r!=i and aug[r][i]!=0:
                f=aug[r][i]/aug[i][i]; aug[r]=[x-f*y for x,y in zip(aug[r],aug[i])]
    return [aug[i][n]/aug[i][i] for i in range(n)]      # multiply by pi
def run(lo,hi,c,P=600):
    Om=math.pi/4; M=len(c)
    def Eh(x):
        Tt=Om*x; g=G[G<=Tt]
        return 4*(1-2*np.cos(g*math.log(x)).sum()/math.sqrt(x))
    def R(x,m): return np.sqrt(x/m)*k(Om*x*np.log(m/x))
    dec={}; errs=tot=0; Ec={}; marg=[]; first=None
    def r(x,cc,unk):
        ms=np.arange(max(2,int(x)-P),int(x)+P); fill=np.ones(len(ms))
        for kk,m in enumerate(ms):
            m=int(m)
            if m<cc: fill[kk]=dec[m] if m in dec else lam_true(m)
            elif m%2==0: fill[kk]=math.log(2) if (m&(m-1))==0 else 0.0
            elif m in unk: fill[kk]=0.0
        if x not in Ec: Ec[x]=Eh(float(x))
        return Ec[x]-(fill*R(float(x),ms)).sum()
    for cc in range(lo|1,hi+1,2):
        unk={cc+4*j for j in range(M)}
        a=sum(float(c[i])*math.pi*r(cc-2-4*i,cc,unk) for i in range(M))
        t=lam_true(cc)
        if t>0 and not SV[cc]: dec[cc]=t; continue
        L=math.log(cc); g=a>0.5*L
        dec[cc]=L if g else 0.0; tot+=1; marg.append(a/L-(1 if SV[cc] else 0))
        if g!=bool(SV[cc]):
            errs+=1
            if first is None: first=cc
    return errs,tot,float(np.std(marg)),first
for M in (1,2,3,4,5):
    c=coeffs(M)
    # leakage of the next unknowns beyond the M solved ones (j' = M, M+1, M+2), in the large-n limit
    leak=[sum(float(c[i])*math.pi*((-1)**(i+j)*2/(math.pi*(2*(i+j)+1))) for i in range(M)) for j in range(M,M+4)]
    out=[]
    for lo,hi in ((1000,2000),(5000,6000),(11000,12000)):
        r_=run(lo,hi,c); out.append(f"{lo}-{hi}: {r_[0]}/{r_[1]} wrong, spread {r_[2]:.3f}")
    print(f"{M} point(s): a(n) = "+" + ".join(f"({x})π·r(n−{2+4*i})" for i,x in enumerate(c))+f"\n     leak from the next unseen neighbours: {', '.join(f'{v:+.3f}' for v in leak)} | "+" | ".join(out),flush=True)
