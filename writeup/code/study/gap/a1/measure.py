import sys,json,numpy as np
from lib import *
a=int(float(sys.argv[1])); b=int(float(sys.argv[2])); out=sys.argv[3]
p,g=cell_primes(a,b); N=len(p); j=g//2-1
ZS=[2,3,5,7,11,13,31]
res={'cell':[a,b],'N':N,'meangap':float(g.mean()),'maxgap':int(g.max())}
def stats(fn):
    ll=[];hit=0;binp=np.zeros(10);bino=np.zeros(10);binn=np.zeros(10)
    for s in range(0,N,10000):
        P=fn(p[s:s+10000]); jj=j[s:s+10000]; r=np.arange(len(jj))
        pt=P[r,jj]; ll.append(-np.log2(np.maximum(pt,1e-300)))
        hit+=int(np.sum(P.argmax(1)==jj))
        bi=np.minimum((P*10).astype(int),9)
        ev=np.zeros(P.shape,bool); ev[r,jj]=True
        m=P>0
        binp+=np.bincount(bi[m],P[m],10); bino+=np.bincount(bi[m],ev[m],10); binn+=np.bincount(bi[m],minlength=10)
    ll=np.concatenate(ll)
    return dict(logloss=float(ll.mean()),ll_se=float(ll.std()/N**.5),hit=hit/N,hit_se=float((hit/N*(1-hit/N)/N)**.5),
       cal_n=binn.tolist(),cal_pred=(binp/np.maximum(binn,1)).tolist(),cal_obs=(bino/np.maximum(binn,1)).tolist(),cal_exp_events=binp.tolist(),cal_obs_events=bino.tolist())
res['expo']=stats(expo)
for z in ZS: res['z%d'%z]=stats(lambda q,z=z: law(q,z))
json.dump(res,open(out,'w'),indent=1)
print('N',N,'meangap',res['meangap'],'max',res['maxgap'])
for k in ['expo']+['z%d'%z for z in ZS]:
    r=res[k]; 
    npass=sum(1 for i in range(10) if r['cal_exp_events'][i]>=100 and abs(r['cal_obs_events'][i]-r['cal_exp_events'][i])<=max(2*r['cal_exp_events'][i]**.5,0.1*r['cal_exp_events'][i]))
    ntot=sum(1 for i in range(10) if r['cal_exp_events'][i]>=100)
    print(k,'LL %.4f +- %.4f  hit %.4f +- %.4f  cal %d/%d'%(r['logloss'],r['ll_se'],r['hit'],r['hit_se'],npass,ntot))
