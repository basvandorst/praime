import modelZ as M, base4, zpred, diag, tab, math
S2t={26:280321221.9302313331,27:560642884.0465403716,28:M.SUMS2_28}
rows=diag.rows
X=[]
for n in range(10,29):
    fn = f'small/ing_{n}.txt' if n<16 else (f'train/ing.txt' if n<26 else f'test/ing_{n}.txt')
    g=base4.ing(fn)[n]; S2=g['sumS2']
    dfn = f'small/dec_{n}.txt' if n<16 else (f'train/dec_{n}.txt' if n<26 else f'test/dec_{n}.txt')
    if n==16: dfn='small/dec_16.txt'
    d=tab.parse(dfn); T=n//2-1
    lin=sum(d['deg'][D][1] for D in d['deg'] if D<=T)
    dg=zpred.kaplin_by_deg(rows,n,diag.Cdiag); ld=sum(dg[D] for D in dg if D<=T)
    dev=lin-ld
    a=M.k4(n,S2,2.0); d3=M.d3N(n,S2)
    I=zpred.Icount(n); q=2.0**n; N=2**(n-2); base=I*I/q; w=2*base*S2/(q*(N-1))
    r=g['kappa']-a-d3-dev
    X.append((n,g['kappa'],a,d3,dev,w*(g['kappa_sr']-2),r))
    print(n,"kappa %.5f resid(kappa-Z)*n2 %+6.1f  dev*n2 %+6.1f  w*dksr*n2 %+6.1f d3N*n2 %.1f"%(g['kappa'],r*n*n,dev*n*n,w*(g['kappa_sr']-2)*n*n,d3*n*n))
def fit(sel):
    import itertools
    Y=[(x[1]-x[2]-x[4]) for x in sel]; Xd=[x[3] for x in sel]
    lam=sum(y*x for y,x in zip(Y,Xd))/sum(x*x for x in Xd)
    Y2=[x[6] for x in sel]; Xs=[x[5] for x in sel]
    c=sum(y*x for y,x in zip(Y2,Xs))/sum(x*x for x in Xs)
    rms=math.sqrt(sum((x[6]*x[0]**2)**2 for x in sel)/len(sel))
    return lam,c,rms
for lo in (17,12):
    sel=[x for x in X if x[0]>=lo]
    lam,c,rms=fit(sel)
    print(f"n>={lo}: lambda (kappa-k4-dev = lambda*d3N) {lam:.4f}; residual coefficient on w*dksr {c:+.3f}; rms resid*n2 {rms:.2f}")
