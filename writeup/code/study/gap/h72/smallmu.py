"""Small-mu diagnostics: P_facet, P(all discs of area < A* empty) = P(A_first >= A*), A* = 2pi/(3 sqrt3),
and the glue mechanism among those samples.  usage: smallmu.py mu N_log2 seed out.json"""
import numpy as np, sys, json, time
sys.path.insert(0, '.')
import qmc58 as Q
from scipy.stats import qmc
ASTAR = 2*np.pi/(3*np.sqrt(3))

def run(mu, N, seed):
    sob = qmc.Sobol(d=7, scramble=True, seed=seed)
    U = sob.random(N)
    x, y = Q.haar_from_uniform(U[:,0], U[:,1])
    t0,t1,g0,g1,phi = U[:,2],U[:,3],U[:,4],U[:,5],U[:,6]
    facet = np.zeros(N,bool); cnt=np.zeros(N,np.int64); jf=np.full(N,-1,np.int64)
    fast = y < Q.YMAX
    bands=[(0.86,2.0),(2.0,4.0),(4.0,8.0),(8.0,16.0),(16.0,32.0),(32.0,Q.YMAX)]
    for (ylo,yhi) in bands:
        sel=np.where(fast&(y>=ylo)&(y<yhi))[0]
        active=sel.copy(); j=0
        while len(active)>0:
            R=np.sqrt(2*(j+phi[active])*mu)
            f0=np.mod(t0[active]+j*g0[active],1.0); f1=np.mod(t1[active]+j*g1[active],1.0)
            K2=int(np.ceil(R.max()/np.sqrt(ylo)))+1; K1=int(np.ceil(R.max()*np.sqrt(yhi)))+1
            per=(2*K1+1)*(2*K2+1); cs=max(1,int(3e6//per))
            hit=np.zeros(len(active),bool); nc=np.zeros(len(active),bool); c=np.zeros(len(active),np.int64)
            for s in range(0,len(active),cs):
                sl=slice(s,s+cs)
                cc,nn=Q.facet_vec(x[active[sl]],y[active[sl]],f0[sl],f1[sl],R[sl],ylo,yhi)
                hit[sl]=cc>0; nc[sl]=nn; c[sl]=cc
            facet[active[hit]]=nc[hit]; cnt[active[hit]]=c[hit]; jf[active[hit]]=j
            active=active[~hit]; j+=1
    slow=~fast
    A1=2*np.pi*(jf+phi)*mu
    # glue in real coordinates, minimal representative
    sy=np.sqrt(y)
    gx=(g0+g1*x)/sy; gy=g1*sy
    best=np.full(N,np.inf); bx=np.zeros(N); by=np.zeros(N)
    for a in range(-2,3):
        for b in range(-2,3):
            px=gx+(a+b*x)/sy; py=gy+b*sy
            d=px*px+py*py; m=d<best
            best[m]=d[m]; bx[m]=px[m]; by[m]=py[m]
    gabs=np.sqrt(best)
    # shortest vector direction (approx: among small combos)
    l1=np.full(N,np.inf); lx=np.zeros(N); ly=np.zeros(N)
    for a in range(-2,3):
        for b in range(-2,3):
            if a==0 and b==0: continue
            px=(a+b*x)/sy; py=b*sy; d=px*px+py*py; m=d<l1
            l1[m]=d[m]; lx[m]=px[m]; ly[m]=py[m]
    l1=np.sqrt(l1)
    sinang=np.abs(bx*ly-by*lx)/np.maximum(gabs*l1,1e-300)   # |sin angle(g, shortest vector)|
    ok=fast
    allempty=(A1>=ASTAR)&ok
    out=dict(mu=mu,N=int(ok.sum()),P_facet=float(facet[ok].mean()),P_allempty=float(allempty[ok].mean()),
             n_facet=int(facet[ok].sum()),n_allempty=int(allempty.sum()),
             J=float(ASTAR/(2*np.pi*mu)), poisson=float(np.exp(-ASTAR**2/(4*np.pi*mu))),
             Ecnt_first=float(cnt[ok].mean()))
    if allempty.sum()>0:
        ae=allempty
        out['allempty_gabs_med']=float(np.median(gabs[ae])); out['allempty_gabs_q10']=float(np.quantile(gabs[ae],0.1))
        out['allempty_frac_gsmall']=float((gabs[ae]*out['J']<0.5).mean())
        out['allempty_frac_gparallel']=float(((sinang[ae]*gabs[ae]*out['J']<0.5)).mean())
        out['allempty_l1_med']=float(np.median(l1[ae])); out['allempty_frac_l1small']=float((l1[ae]<0.5).mean())
        out['gabs_med_all']=float(np.median(gabs[ok])); out['l1_med_all']=float(np.median(l1[ok]))
    if facet[ok].sum()>0:
        fa=facet&ok
        out['facet_gabs_med']=float(np.median(gabs[fa])); out['facet_frac_gparallel']=float(((sinang[fa]*gabs[fa]*out['J']<0.5)).mean())
        out['facet_frac_gsmall']=float((gabs[fa]*out['J']<0.5).mean()); out['facet_l1_med']=float(np.median(l1[fa]))
        out['facet_A1_med']=float(np.median(A1[fa])); out['facet_cnt_med']=float(np.median(cnt[fa]))
    return out

if __name__=="__main__":
    mu=float(sys.argv[1]); L=int(sys.argv[2]); seed=int(sys.argv[3]); outf=sys.argv[4]
    t=time.time(); o=run(mu,2**L,seed); o['t']=time.time()-t
    print(json.dumps(o)); json.dump(o,open(outf,'w'),indent=1)
