import sys,time,itertools
from s_decode4 import *
w,k,K0=kern(0.0)
COMB=np.array(list(itertools.product((0,1),repeat=12)),dtype=float)
def run(lo,hi,f,T,lam,lead=24,decay=0.25,P=500,J=12,tdecay=None):
    Om=f*math.pi
    if Om*(hi+2*(J+T)+10)>G[-1]: return None
    def Eh(x):
        Tt=Om*x; g=G[G<=Tt]
        return (K0/Om)*(1-2*np.cos(g*math.log(x)).sum()/math.sqrt(x))
    def R(x,m): return np.sqrt(x/m)*k(Om*x*np.log(m/x))
    dec={}; errs=tot=0; Ec={}; bad=[]
    for c in range(lo|1,hi+1,2):
        win=[c+2*i for i in range(J)]; tail=[win[-1]+2*(i+1) for i in range(T)]
        last=tail[-1] if T else win[-1]
        S=np.arange(max(3,c-lead),last+0.01,1.0)
        ms=np.arange(max(2,c-P),last+P); fill=np.ones(len(ms))
        for kk,m in enumerate(ms):
            m=int(m)
            if m<c: fill[kk]=dec[m] if m in dec else lam_true(m)
            elif m%2==0: fill[kk]=math.log(2) if (m&(m-1))==0 else 0.0
            elif m<=last: fill[kk]=0.0
        for x in S:
            if x not in Ec: Ec[x]=Eh(float(x))
        base=np.array([Ec[x]-(fill*R(float(x),ms)).sum() for x in S])
        A=np.array([[math.log(cj)*R(float(x),float(cj)) for cj in win] for x in S])
        wt=np.exp(-(decay if tdecay is None else tdecay)*np.maximum(0,S-c))
        if T:
            At=np.array([[R(float(x),float(cj)) for cj in tail] for x in S])     # tail unknowns in natural units, prior mean 2 per odd number
            base=base-At@(2*np.ones(T))
            Wm=np.diag(wt); M=At.T@Wm@At+lam*np.eye(T)
            Pj=np.eye(len(S))-At@np.linalg.solve(M,At.T@Wm)                       # removes what the tail can explain (ridge)
            A2=Pj@A; b2=Pj@base
            # cost = weighted residual after optimal tail + ridge penalty  ==  r^T W Pj r  for r = A b - base
            Rm=(COMB@A.T-base)                                                   # patterns x samples
            cost=np.einsum('ps,ps->p',Rm*wt,(Rm@Pj.T))
        else:
            cost=(((COMB@A.T-base)**2)*wt).sum(axis=1)
        b0=COMB[np.argmin(cost)][0]
        t=lam_true(c)
        if t>0 and not SV[c]: dec[c]=t; continue
        dec[c]=math.log(c)*b0; tot+=1
        if (b0==1)!=bool(SV[c]):
            errs+=1
            if len(bad)<3: bad.append(c)
    return errs,tot,bad
if __name__=="__main__":
    cfgs=[(0,0,None),(12,1.0,None),(12,0.1,None),(24,1.0,None),(24,0.1,None),(24,1.0,0.1),(40,1.0,0.08)]
    for lo,hi in ((1000,1500),(5000,5500)):
        for f in (0.2,0.167,0.143,0.125):
            out=[]
            for T,lam,td in cfgs:
                r=run(lo,hi,f,T,lam,tdecay=td); out.append("—" if r is None else str(r[0]))
            print(f"{lo}-{hi} zeros to {f:.3f}πn | errors of 250 for (tail,ridge,decay) {[(a,b,c if c else 0.25) for a,b,c in cfgs]}: "+" ".join(out),flush=True)
