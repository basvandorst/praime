"""The exact random-sign null for the fragment signed sum: Z = Stot / sqrt(sum B^2) (= 1 under
random signs), with a sign-flip null for comparison.  Also sum B^2 per Y."""
import sys, math, json
import numpy as np
sys.path.insert(0,'/home/bas/praime/writeup/code/study/gap/h213')
import core

def one(Y, xs, x2):
    a,k,g,alpha,_,_=core.minim(Y,xs,x2)
    t=alpha-a; psi=(t-np.floor(t))-0.5
    nar=k>0.44*g**(-1/6)
    if not nar.any(): return None
    xn=xs[nar]; pn=psi[nar]; kn=k[nar]; x2n=x2[nar]
    rn=Y%x2n; jn=np.rint(kn*rn/x2n.astype(np.float64)).astype(np.int64)%kn; nn=Y//x2n
    gap=np.diff(xn)!=1
    sr=np.flatnonzero(np.concatenate(([True],gap)))
    sp=np.flatnonzero(np.concatenate(([True],gap|(np.diff(kn)!=0)|(np.diff(nn)!=0)|(np.diff(jn)!=0))))
    B=np.add.reduceat(pn,sr); ends=np.append(sr[1:],xn.size); ell=(ends-sr).astype(float)
    ridx=np.searchsorted(sr,sp,side='right')-1
    f=np.bincount(ridx,minlength=sr.size).astype(float)==1.0
    Bf=B[f]
    return float(Bf.sum()), float((Bf*Bf).sum()), int(Bf.size), float((alpha>=a).sum()), float(ell[f].mean())

def main():
    Yc,nY,seed=int(float(sys.argv[1])),int(sys.argv[2]),int(sys.argv[3])
    X=int(math.isqrt(Yc)//2); xs,x2=core.block(X)
    rng=np.random.default_rng(seed)
    S=[];Q=[];N=[];V=[];L=[]
    for Y in np.unique(rng.integers(Yc,Yc+int(0.2*Yc),size=nY)):
        r=one(int(Y),xs,x2)
        if r: S.append(r[0]);Q.append(r[1]);N.append(r[2]);V.append(r[3]);L.append(r[4])
    S=np.array(S);Q=np.array(Q);N=np.array(N,float);V=np.array(V)
    Z=S/np.sqrt(Q)                     # = 1 in rms under random signs
    rmsZ=float(np.sqrt((Z**2).mean())); se=rmsZ/math.sqrt(2*len(Z))
    print(f"Y={Yc:.1e} nY={len(S)} Nfrag/Y={N.mean():.1f} ell={np.mean(L):.2f} "
          f"rms(Z)={rmsZ:.4f} +- {se:.4f}  mean(Z)={Z.mean():+.4f}  "
          f"rms(S)={S.std():.3f} sqrt(mean Q)={math.sqrt(Q.mean()):.3f} "
          f"rms(S)/mu={S.std()/V.mean():.5f} B2/N={Q.sum()/N.sum():.4f}")
    json.dump({'Yc':float(Yc),'S':S.tolist(),'Q':Q.tolist(),'N':N.tolist(),'V':V.tolist(),
               'rmsZ':rmsZ,'se':se}, open(f'z{int(math.log10(Yc))}.json','w'))

main()
