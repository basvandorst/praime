import math
from known import *
R=rows()
xs=[];ys=[];ws=[]
for r in R:
    x=r['x'];e=r['e']
    dfull=e['psi_odd']-x+L2P+math.log(2)*math.floor(math.log2(x))
    z=dfull**2/x
    res=r['c']-r['cb']
    xs.append(z);ys.append(res);ws.append(1/r['sc']**2)
    print(f"{x:>10d} Dfull/sqrt(x)={dfull/math.sqrt(x):+.4f} D^2/x={z:.4f} resid(c-cbulk)={res:+.3f}+-{r['sc']:.3f} tX={e.get('tX',0):.4f} sumX/D={e['sumX']/e['diag']:.5f}")
W=sum(ws);mx=sum(w*a for w,a in zip(ws,xs))/W;my=sum(w*a for w,a in zip(ws,ys))/W
sxx=sum(w*(a-mx)**2 for w,a in zip(ws,xs));sxy=sum(w*(a-mx)*(b-my) for w,a,b in zip(ws,xs,ys))
sl=sxy/sxx;print("slope of resid on D^2/x:",sl,"+-",1/math.sqrt(sxx),"intercept at mean:",my, "mean z",mx)
