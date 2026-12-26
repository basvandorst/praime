import numpy as np, json, math
import importlib.util
spec=importlib.util.spec_from_file_location('rl','ref_local.py'); 
src=open('ref_local.py').read().replace('\nmain()\n','\n')
ns={}; exec(src,ns)
block=ns['block']; crossings=ns['crossings']
res=[]
for Y in (10**9,3*10**8):
    for e in (0.42,0.46,0.50):
        X=int(Y**e); xs,xf,gam,bk,t,full=block(Y,X); xlo,xhi=xs[0]-0.5,xs[-1]+0.5
        Ak={int(k):float(t[bk==k].sum()) for k in np.unique(bk)}
        sumabs=sum(abs(v) for v in Ak.values()); sumsq=sum(v*v for v in Ak.values())
        row=dict(Y=Y,e=e,X=X,share_sq_k1=Ak.get(1,0)**2/sumsq,share_abs_k1=abs(Ak.get(1,0))/sumabs,sumabs=sumabs)
        gc=Y/(1.5*X)**3; K0=int(1.145*gc**(-1/3))
        inw=np.zeros(len(xs),dtype=bool)
        for kmax in (1,2,3,5,8,K0):
            for k in range((1 if kmax==1 else 0),kmax+1):
                if k==0: continue
                for (xst,n,j) in crossings(Y,xlo,xhi,k):
                    g=Y/xst**3; inw|=np.abs(xf-xst)<=3/math.sqrt(g)
            row[f'kmax{kmax}']=dict(cover=float(inw.mean()),out=float(t[~inw].sum()),out_over_sumabs=float(abs(t[~inw].sum())/sumabs))
        # also: k=1 windows with own-cell only vs all cells inside k=1 windows
        res.append(row); print(json.dumps(row))
json.dump(res,open('ref_cover.json','w'),indent=1)
