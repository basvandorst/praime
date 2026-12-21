import sys,time
from s_decode4 import *
w,k,K0=kern(0.0)
def run(lo,hi,f,offs,U,lam,P=600,thr=0.5):
    """a(n) = first unknown of the ridge solution of  r(n - d) = sum_j u_j R(n-d, n+2j),  d in offs (left samples), j < U"""
    Om=f*math.pi
    if Om*(hi+10)>G[-1]: return None
    def Eh(x):
        Tt=Om*x; g=G[G<=Tt]
        return (K0/Om)*(1-2*np.cos(g*math.log(x)).sum()/math.sqrt(x))
    def R(x,m): return np.sqrt(x/m)*k(Om*x*np.log(m/x))
    dec={}; errs=tot=0; Ec={}; bad=[]; marg=[]
    for c in range(lo|1,hi+1,2):
        xs=[c-d for d in offs]; fut=[c+2*j for j in range(U)]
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
        mu=2*np.ones(U)                                    # prior mean of Lambda on odd numbers
        u=mu+np.linalg.solve(S.T@S+lam*np.eye(U),S.T@(np.array(r)-S@mu))
        t=lam_true(c)
        if t>0 and not SV[c]: dec[c]=t; continue
        L=math.log(c); g=u[0]>thr*L
        dec[c]=L if g else 0.0; tot+=1; marg.append(u[0]/L-(1 if SV[c] else 0))
        if g!=bool(SV[c]):
            errs+=1
            if len(bad)<3: bad.append(c)
    return errs,tot,float(np.std(marg))
if __name__=="__main__":
    tests=[("2 samples at 2,6 (hand formula)",[2,6],2,1e-9),("3 samples 2,6,10",[2,6,10],3,1e-9),("left 8, 4 unknowns",list(range(1,9)),4,1e-3),("left 16, 8 unknowns",list(range(1,17)),8,1e-3),
           ("left 24, 8 unknowns",list(range(1,25)),8,1e-3),("left 24, 12 unknowns",list(range(1,25)),12,1e-3),("left 40, 12 unknowns",list(range(1,41)),12,1e-3),("left 40, 12 unknowns, ridge 0.03",list(range(1,41)),12,3e-2),
           ("left 0..24 (incl. n), 12 unknowns",list(range(0,25)),12,1e-3),("left 0..40 (incl. n), 16 unknowns, ridge 0.01",list(range(0,41)),16,1e-2)]
    for f in (0.333,0.25,0.2):
        for lo,hi in ((1000,1500),(5000,5500)):
            print(f"zeros to {f:.3f}πn, {lo}-{hi}:",flush=True)
            for name,offs,U,lam in tests:
                r=run(lo,hi,f,offs,U,lam)
                print(f"   {name:46s} errors {r[0]:3d} of {r[1]}   spread of a(n)/ln n around its target {r[2]:.2f}",flush=True)
