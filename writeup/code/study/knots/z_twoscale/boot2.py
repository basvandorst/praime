# Prime-side pair terms (kernel units) for class combos (1,1),(5,5),(1,5) with prime bootstrap; windows Phi_4(k/M), M = lam*xc.
import sys, math, numpy as np; from sympy import primerange
x1=int(sys.argv[1]); x2=int(sys.argv[2]); lams=[float(x) for x in sys.argv[3].split(',')]; B=int(sys.argv[4]); out=sys.argv[5]
rng=np.random.default_rng(int(sys.argv[6]) if len(sys.argv)>6 else 1)
xc=math.sqrt(x1*x2); KMAX=int(9*max(lams)*xc)+1
Q={c:np.array([p for p in primerange(x1,x2) if p%8==c]) for c in (1,5)}; N={c:len(Q[c]) for c in (1,5)}
sq=np.ones(KMAX+1,dtype=bool); sq[0]=False
for dd in range(2,int(math.isqrt(KMAX))+1): sq[dd*dd::dd*dd]=False
ks=np.nonzero(sq&(np.arange(KMAX+1)%2==1))[0]; ks=ks[ks>1]
Phi=lambda x: x**4*np.exp(-x*x/2)
tabs={}
for c in (1,5):
    for p in Q[c]:
        t=-np.ones(int(p),dtype=np.int8); t[0]=0; t[(np.arange(1,p)**2)%p]=1; tabs[int(p)]=t
W={c:np.vstack([np.ones(N[c]),np.array([np.bincount(rng.integers(0,N[c],N[c]),minlength=N[c]) for _ in range(B)])]).astype(np.float32) for c in (1,5)}  # row 0 = full data
Wsq={c:W[c]**2 for c in (1,5)}
nl=len(lams); acc={cc:np.zeros((nl,B+1)) for cc in [(1,1),(5,5),(1,5)]}; den=np.zeros(nl)
CH=40000
for lo in range(0,len(ks),CH):
    k=ks[lo:lo+CH]; chi={}; nz={}
    for c in (1,5):
        m=np.empty((N[c],len(k)),dtype=np.float32)
        for i,p in enumerate(Q[c]): m[i]=tabs[int(p)][k%p]
        chi[c]=W[c]@m; nz[c]=Wsq[c]@(m!=0).astype(np.float32)
    for j,lam in enumerate(lams):
        w=Phi(k/(lam*xc)); den[j]+=w.sum()
        acc[(1,1)][j]+=((chi[1]**2-nz[1])*w).sum(1); acc[(5,5)][j]+=((chi[5]**2-nz[5])*w).sum(1); acc[(1,5)][j]+=((chi[1]*chi[5])*w).sum(1)
res={}
for cc in acc:
    if cc[0]==cc[1]:
        s=W[cc[0]].sum(1).astype(np.float64); W2=(s*s-(Wsq[cc[0]].sum(1)))/xc
    else: W2=(W[1].sum(1)*W[5].sum(1)).astype(np.float64)/xc
    v=acc[cc]/den[:,None]/W2[None,:]; res[cc]=v
print('cell [%d,%d) xc=%.1f N1=%d N5=%d  KMAX=%d  B=%d'%(x1,x2,xc,N[1],N[5],KMAX,B))
print('%5s | %18s %18s %18s | %18s %18s'%('lam','pair11','pair55','pair15','D=(11+55-2*15)/4','11-55'))
for j,lam in enumerate(lams):
    a,b,c=res[(1,1)][j],res[(5,5)][j],res[(1,5)][j]; D=(a+b-2*c)/4; dif=a-b
    f=lambda v:'%8.3f +- %6.3f'%(v[0],v[1:].std())
    print('%5.2f | %18s %18s %18s | %18s %18s'%(lam,f(a),f(b),f(c),f(D),f(dif)))
np.savez(out,lams=lams,p11=res[(1,1)],p55=res[(5,5)],p15=res[(1,5)])
