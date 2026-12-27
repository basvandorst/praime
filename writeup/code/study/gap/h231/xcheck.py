"""Second implementation: h224's mine.minim_mine against h213's core.minim, fragment statistics."""
import sys, math
import numpy as np
sys.path.insert(0,'/home/bas/praime/writeup/code/study/gap/h213')
sys.path.insert(0,'/home/bas/praime/writeup/code/study/gap/h224')
import core
import types
_src=open("/home/bas/praime/writeup/code/study/gap/h224/mine.py").read()
_src=_src.rsplit("main()",1)[0]
mine=types.ModuleType("mine")
mine.__dict__["__name__"]="mine"
exec(compile(_src,"mine.py","exec"),mine.__dict__)
rng=np.random.default_rng(99)
for Yc,nY in ((10**10,8),(10**12,3)):
    X=int(math.isqrt(Yc)//2); xs,x2=core.block(X)
    da=0.0; dk=0; dn=0; ds=0.0; tot=0
    for Y in rng.integers(Yc,Yc+int(0.2*Yc),size=nY):
        Y=int(Y)
        a1,k1,g,alpha,_,_=core.minim(Y,xs,x2)
        a2,k2=mine.minim_mine(Y,xs,x2)
        da=max(da,float(np.abs(a1-a2).max())); dk+=int((k1!=k2).sum())
        for a,k,tag in ((a1,k1,'c'),(a2,k2,'m')):
            t=alpha-a; psi=(t-np.floor(t))-0.5
            nar=k>0.44*g**(-1/6)
            xn=xs[nar]; pn=psi[nar]; kn=k[nar]; x2n=x2[nar]
            rn=Y%x2n; jn=np.rint(kn*rn/x2n.astype(np.float64)).astype(np.int64)%kn; nn=Y//x2n
            gap=np.diff(xn)!=1
            sr=np.flatnonzero(np.concatenate(([True],gap)))
            sp=np.flatnonzero(np.concatenate(([True],gap|(np.diff(kn)!=0)|(np.diff(nn)!=0)|(np.diff(jn)!=0))))
            B=np.add.reduceat(pn,sr); ends=np.append(sr[1:],xn.size)
            ridx=np.searchsorted(sr,sp,side='right')-1
            f=np.bincount(ridx,minlength=sr.size).astype(float)==1.0
            if tag=='c': s1=(B[f].sum(), np.sign(B[f]).sum(), int(f.sum()))
            else: s2=(B[f].sum(), np.sign(B[f]).sum(), int(f.sum()))
        dn+=abs(s1[2]-s2[2]); ds=max(ds,abs(s1[0]-s2[0])); tot+=s1[2]
    print(f"Y~{Yc:.0e} nY={nY}: max|da|={da:.2e} k-diffs={dk} nfrag-diffs={dn} max|dStot|={ds:.2e} frags={tot}")
