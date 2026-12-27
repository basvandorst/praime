"""Why is rms(Z) sub-null?  (1) sign-flip validation of the estimator, (2) adjacent-fragment
correlation, (3) fragment-vs-bulk cancellation, (4) Z with fragments only vs all narrow runs."""
import sys, math, json
import numpy as np
sys.path.insert(0,'/home/bas/praime/writeup/code/study/gap/h213')
import core

def one(Y, xs, x2, rng):
    a,k,g,alpha,_,_=core.minim(Y,xs,x2)
    t=alpha-a; psi=(t-np.floor(t))-0.5
    nar=k>0.44*g**(-1/6)
    if not nar.any(): return None
    xn=xs[nar]; pn=psi[nar]; kn=k[nar]; x2n=x2[nar]
    rn=Y%x2n; jn=np.rint(kn*rn/x2n.astype(np.float64)).astype(np.int64)%kn; nn=Y//x2n
    gap=np.diff(xn)!=1
    sr=np.flatnonzero(np.concatenate(([True],gap)))
    sp=np.flatnonzero(np.concatenate(([True],gap|(np.diff(kn)!=0)|(np.diff(nn)!=0)|(np.diff(jn)!=0))))
    B=np.add.reduceat(pn,sr); ends=np.append(sr[1:],xn.size)
    ridx=np.searchsorted(sr,sp,side='right')-1
    f=np.bincount(ridx,minlength=sr.size).astype(float)==1.0
    Bf=B[f]; Bb=B[~f]
    Q=float((Bf*Bf).sum()); S=float(Bf.sum())
    # sign-flip null: random signs on the SAME magnitudes
    sgn=rng.choice([-1.0,1.0],size=Bf.size)
    Sf=float((np.abs(Bf)*sgn).sum())
    # adjacent correlation among fragments (consecutive in x)
    adj=float(np.sum(Bf[:-1]*Bf[1:])) if Bf.size>1 else 0.0
    # all narrow runs
    Qa=float((B*B).sum()); Sa=float(B.sum())
    return S,Q,Sf,adj,Bf.size,float(Bb.sum()),float((Bb*Bb).sum()),Sa,Qa,float((alpha>=a).sum())

def main():
    Yc,nY,seed=int(float(sys.argv[1])),int(sys.argv[2]),int(sys.argv[3])
    X=int(math.isqrt(Yc)//2); xs,x2=core.block(X)
    rng=np.random.default_rng(seed)
    out=[]
    for Y in np.unique(rng.integers(Yc,Yc+int(0.2*Yc),size=nY)):
        r=one(int(Y),xs,x2,rng)
        if r: out.append(r)
    A=np.array(out)
    S,Q,Sf,adj,n,Sb,Qb,Sa,Qa,V=[A[:,i] for i in range(10)]
    Z=S/np.sqrt(Q); Zf=Sf/np.sqrt(Q); Za=Sa/np.sqrt(Qa)
    r=lambda z: float(np.sqrt((z**2).mean()))
    print(f"Y={Yc:.1e} nY={len(A)} Nfrag/Y={n.mean():.1f}")
    print(f"  rms(Z) true      = {r(Z):.4f} +- {r(Z)/math.sqrt(2*len(A)):.4f}")
    print(f"  rms(Z) sign-flip = {r(Zf):.4f} +- {r(Zf)/math.sqrt(2*len(A)):.4f}   (must be 1.00)")
    print(f"  adjacent: sum B_i B_(i+1) / sum B^2 = {adj.sum()/Q.sum():+.4f}   (random: 0)")
    print(f"  implied rms(Z)^2 from adjacency only = {1+2*adj.sum()/Q.sum():.4f}")
    print(f"  bulk:  rms(Zbulk)={r(Sb/np.sqrt(Qb)):.4f}   corr(S_frag,S_bulk)={np.corrcoef(S,Sb)[0,1]:+.4f}")
    print(f"  all narrow runs: rms(Za)={r(Za):.4f}   rms(S_frag+S_bulk)/mu={ (S+Sb).std()/V.mean():.5f}")

main()
