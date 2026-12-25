import numpy as np, json
V=np.load('V_1e9_30000.npy').astype(float); n=len(V); Y0=10**9
cp=0.692543094; z=Y0**0.41; A=Y0**0.5; mu=cp*Y0**(1/3)*np.log(A/z)
out=dict(n=n,mean=float(V.mean()),sd=float(V.std()),mu_law=float(mu),mean_over_mu=float(V.mean()/mu))
# autocorrelation / correlation length
d=V-V.mean(); ac={k:float((d[:-k]*d[k:]).mean()/d.var()) for k in (1,10,30,100,300,1000,3000,10000)}
out['autocorr']=ac
# window means and excursions
res={}
for L in (100,300,1000,3000,10000,30000):
    m=n//L; W=V[:m*L].reshape(m,L); means=W.mean(1); 
    exc=np.abs(W-means[:,None]).max(1)
    res[L]=dict(nwin=m,sd_of_means=float(means.std()) if m>1 else None,mean_of_means=float(means.mean()),
        max_dev_of_means_from_mu=float(np.abs(means-mu).max()),rel=float(np.abs(means-mu).max()/mu),
        mean_max_excursion=float(exc.mean()),max_excursion=float(exc.max()),rw_pred=float(np.sqrt(0.73*L)))
    print(L,json.dumps(res[L]))
out['windows']=res
# increments variance saturation
inc={k:float((V[k:]-V[:-k]).var()) for k in (1,3,10,30,100,300,1000,3000,10000)}
out['inc_var']=inc; print('incvar',inc); print('autocorr',ac); print(out['mean'],out['sd'],mu,out['mean_over_mu'])
json.dump(out,open('windows.json','w'))
