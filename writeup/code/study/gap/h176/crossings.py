import numpy as np, json, math
Y=10**8
out={}
for X,npts in [(3981,None),(10000,5000),(2512,None),(6310,None)]:
    xs=np.arange(X+1,2*X+1,dtype=np.int64)
    if npts: xs=xs[:npts]
    xf=xs.astype(np.float64); gam=Y/xf**3; beta=(Y%(xs*xs))/(xs*xs).astype(np.float64)
    Wmax=int(1.145*gam.max()**(-1/3))+3; best=np.full(len(xs),np.inf); bk=np.zeros(len(xs),dtype=np.int64)
    for k in range(1,Wmax+1):
        v=k*k*gam+np.abs(k*beta-np.round(k*beta)); ok=(v<best)&(k<=1.145*gam**(-1/3)+2); best[ok]=v[ok]; bk[ok]=k
    a=1-best; u=Y/xf-a; psi=(u-np.floor(u))-0.5
    c1=(bk==1); A1=float(psi[c1].sum())
    # crossings of Y/x^2 through integers: floor(Y/x^2) changes
    fl=np.floor(Y/xf**2); cross=np.where(np.diff(fl)!=0)[0]  # index i: between xs[i], xs[i+1]
    gc=Y/(1.5*X)**3; hw=int(3/math.sqrt(gc))
    inwin=np.zeros(len(xs),dtype=bool)
    bumps=[]
    for i in cross:
        lo=max(0,i-hw); hi=min(len(xs),i+hw+1); inwin[lo:hi]=True
        bumps.append(float(psi[lo:hi][c1[lo:hi]].sum()))
    A1_win=float(psi[c1&inwin].sum()); A1_out=float(psi[c1&~inwin].sum())
    # all-cell tilted sum inside/outside windows
    T_all_win=float(psi[inwin].sum()); T_all_out=float(psi[~inwin].sum())
    Aks={int(k):float(psi[bk==k].sum()) for k in np.unique(bk)}
    T=sum(abs(v) for v in Aks.values())
    pred=0.3*gc**-0.5*math.sqrt(max(1,len(cross)))
    out[f'X{X}']=dict(n=len(xs),gamma_c=gc,n_crossings=len(cross),halfwidth=hw,frac_in_windows=float(inwin.mean()),
        A1=A1,A1_in_windows=A1_win,A1_outside=A1_out,bumps=bumps,rms_bump=float(np.sqrt(np.mean(np.square(bumps)))) if bumps else None,
        gamma_m12=gc**-0.5,pred_A1_0p3_sqrtcross=pred,T=T,sum_all_cells_in_windows=T_all_win,sum_all_cells_outside=T_all_out,
        budget_eps025=0.25*0.69*Y**(1/3)*math.log(2))
    print(X,{k:(round(v,3) if isinstance(v,float) else v) for k,v in out[f'X{X}'].items() if k!='bumps'}); print('  bumps',[round(b,1) for b in bumps])
json.dump(out,open('crossings.json','w'),indent=1)
