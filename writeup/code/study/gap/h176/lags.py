import numpy as np, json, math
Y=10**8
def cells(X,npts=None):
    xs=np.arange(X+1,2*X+1,dtype=np.int64)
    if npts: xs=xs[:npts]
    xf=xs.astype(np.float64); gam=Y/xf**3; beta=(Y%(xs*xs))/(xs*xs).astype(np.float64)
    Wmax=int(1.145*gam.max()**(-1/3))+3; best=np.full(len(xs),np.inf); bk=np.zeros(len(xs),dtype=np.int64)
    for k in range(1,Wmax+1):
        v=k*k*gam+np.abs(k*beta-np.round(k*beta)); ok=(v<best)&(k<=1.145*gam**(-1/3)+2); best[ok]=v[ok]; bk[ok]=k
    a=1-best; u=Y/xf-a; psi=(u-np.floor(u))-0.5
    return xs,bk,psi,beta
out={}
for X,npts in [(3981,None),(10000,5000)]:
    xs,bk,psi,beta=cells(X,npts); n=len(xs); diag=(psi**2).sum()
    tot=sum(psi[bk==k].sum()**2 for k in np.unique(bk))
    # off-diagonal by lag d, same cell
    lag={}
    for d in range(1,301):
        same=bk[:-d]==bk[d:]; lag[d]=float(2*(psi[:-d][same]*psi[d:][same]).sum())
    off=sum(lag.values()); 
    # decompose lag contributions by whether d % k == 0 (k = cell of the pair)
    res0=0.0; resn=0.0
    for d in range(1,301):
        same=bk[:-d]==bk[d:]; kk=bk[:-d][same]; pr=psi[:-d][same]*psi[d:][same]
        m=(d%kk==0); res0+=2*pr[m].sum(); resn+=2*pr[~m].sum()
    # per cell: size, A_k, A_k^2/(size/12), and the mean run length proxy: sum over lags d=jk of corr
    percell={}
    for k in np.unique(bk):
        m=(bk==k); sz=int(m.sum()); A=float(psi[m].sum()); percell[int(k)]=dict(size=sz,A=A,ratio=A*A/(sz/12))
    out[f'X{X}']=dict(n=n,diag=float(diag),n_over_12=n/12,sum_Ak2=float(tot),off_total_lags_le300=float(off),ratio=float(tot/diag),
        off_lag_multiple_of_k=float(res0),off_lag_other=float(resn),first_lags={d:lag[d] for d in range(1,13)},percell=percell)
    print(X,{k:v for k,v in out[f'X{X}'].items() if k!='percell'}); print(' cells',percell)
json.dump(out,open('lags.json','w'),indent=1)
