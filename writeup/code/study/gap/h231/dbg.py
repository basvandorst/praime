import sys, math
import numpy as np
sys.path.insert(0,'/home/bas/praime/writeup/code/study/gap/h213')
import core
Y=10**10+12345; X=int(math.isqrt(Y)//2); xs,x2=core.block(X)
a,k,g,alpha,_,_=core.minim(Y,xs,x2)
t=alpha-a; psi=(t-np.floor(t))-0.5
beta=(Y%x2)/x2.astype(np.float64)
nar=k>0.44*g**(-1/6)
xn=xs[nar]; pn=psi[nar]; kn=k[nar]; bn=beta[nar]; x2n=x2[nar]; gn=g[nar]; an=alpha[nar]; aa=a[nar]
rn=Y%x2n; jn=np.rint(kn*rn/x2n.astype(np.float64)).astype(np.int64)%kn; nn=Y//x2n
gap=np.diff(xn)!=1
newr=np.concatenate(([True],gap)); newp=np.concatenate(([True],gap|(np.diff(kn)!=0)|(np.diff(nn)!=0)|(np.diff(jn)!=0)))
sr=np.flatnonzero(newr); sp=np.flatnonzero(newp)
B=np.add.reduceat(pn,sr); ends=np.append(sr[1:],xn.size); ell=(ends-sr).astype(float)
ridx=np.searchsorted(sr,sp,side='right')-1
npass=np.bincount(ridx,minlength=sr.size).astype(float)
f=npass==1.0
st=sr[f]; en=ends[f]; Bf=B[f]; Lf=ell[f]
print('nfrag',Bf.size,'ell mean',Lf.mean())
for name,cc,th in (('alpha, -beta', an[st], (-bn[st])%1.0),
                   ('alpha-a, -beta', (an[st]-aa[st])%1.0, (-bn[st])%1.0),
                   ('alpha-a, +beta', (an[st]-aa[st])%1.0, bn[st]%1.0)):
    Lmax=int(Lf.max()); H=np.arange(Lmax,dtype=float)
    M=cc[:,None]+H[None,:]*th[:,None]+gn[st][:,None]*H[None,:]**2
    mask=H[None,:]<Lf[:,None]
    Brec=(((M-np.floor(M))-0.5)*mask).sum(axis=1)
    r=np.abs(Brec-Bf)
    print(f'{name:18s} resid med {np.median(r):.3e} max {r.max():.3e} frac<1e-9 {(r<=1e-9).mean():.4f}')
# direct: check alpha advance within one fragment
i=0; s,e=st[i],en[i]
print('cols',xn[s:e][:6],'alpha',an[s:e][:4],'a',aa[s:e][:4])
print('alpha diffs',np.diff(an[s:e])[:4],' -beta0',(-bn[s])%1.0,' beta0',bn[s])
