import numpy as np, math, sys, time
from race5 import Z1,Z2,PSI,PSI2,R,DIG
def dev_grid(Ls,K=4):
    """deviations in units of sqrt(x)/ln x for an array of L = ln x; returns array (len, 4) for digits 1,3,7,9"""
    out=np.empty((len(Ls),4))
    rho1=0.5+1j*Z1; rho2=0.5+1j*Z2
    for a in range(0,len(Ls),150):
        L=Ls[a:a+150][:,None]
        def S(g,rho):
            z=rho[None,:]*L; s=np.ones_like(z); t=np.ones_like(z)
            for k in range(1,K+1): t=t*k/z; s=s+t
            return (np.exp(1j*g[None,:]*L)/rho[None,:]*s).sum(axis=1)
        S1=S(Z1,rho1); S2=2*np.real(S(Z2,rho2))
        Lf=Ls[a:a+150]
        sq=1+2/Lf+8/Lf**2+48/Lf**3            # li(sqrt x) = (2 sqrt x / L)(1 + 2/L + 8/L^2 + ...): in units sqrt(x)/L the square term is R*2*(...)/8
        for j,d in enumerate(DIG):
            out[a:a+150,j]=-(2*np.real(np.conj(PSI[d])*S1)+PSI2[d]*S2)/4-R[d]*2*sq/8
    return out-out.mean(axis=1,keepdims=True)
if __name__=="__main__":
    u0=math.log(float(sys.argv[1])); u1=math.log(float(sys.argv[2])); du=float(sys.argv[3])
    Ls=np.arange(u0,u1,du); t0=time.time(); D=dev_grid(Ls)
    np.save(f"race5_D_{sys.argv[4]}.npy",D); np.save(f"race5_L_{sys.argv[4]}.npy",Ls)
    order=np.argsort(-D,axis=1)                      # indices of digits by decreasing count
    code=np.array([int("".join(str(DIG[j]) for j in row)) for row in order])
    srt=-np.sort(-D,axis=1); margin=np.min(srt[:,:-1]-srt[:,1:],axis=1)
    print(f"scanned ln x from {u0:.3f} to {u1:.3f} (x up to {math.exp(u1):.2e}) in steps of {du}: {len(Ls)} points, {time.time()-t0:.0f}s")
    import collections
    share=collections.Counter(code)
    print("share of the scan per ordering:"," ".join(f"{k}:{100*v/len(code):.1f}%" for k,v in sorted(share.items(),key=lambda kv:-kv[1])))
    for target in (1793,1937,1973,9173,9713):
        idx=np.nonzero(code==target)[0]
        if not len(idx): print(f"{target}: no point of the scan has this order"); continue
        # group into runs
        runs=np.split(idx,np.nonzero(np.diff(idx)>1)[0]+1)
        best=[(float(margin[r].max()),r) for r in runs]
        first=runs[0]; firstgood=next((r for m_,r in best if m_>0.05),None)
        desc=f"{target}: {len(runs)} stretches; first at x ≈ {math.exp(Ls[first[0]]):.4e} (lasting a factor {math.exp(Ls[first[-1]]-Ls[first[0]]+du):.5f}, margin {margin[first].max():.3f})"
        if firstgood is not None: desc+=f"; first with margin > 0.05: x ≈ {math.exp(Ls[firstgood[0]]):.4e} to {math.exp(Ls[firstgood[-1]]):.4e}, margin {margin[firstgood].max():.3f}"
        print(desc,flush=True)
