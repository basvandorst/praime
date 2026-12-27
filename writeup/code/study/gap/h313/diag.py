import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pl, numpy as np, json
from oct import runs_of
out={}
for Y in (10**8,10**9,10**10):
    d = pl.block(Y); u,pid,xs = pl.narrow_u(d)
    st,L = runs_of(pid,xs,u)
    k = d['k'][pid[st]].astype(float); Lf=L.astype(float)
    der = (Lf**2/k + (k**2-1)/(12*k)).sum()/Lf.sum()
    t1 = (Lf**2/k).sum()/Lf.sum(); t2 = ((k**2-1)/(12*k)).sum()/Lf.sum()
    # resonant runs in the octave: k | m for some m in (1024,2048]
    print('Y=%-9g runs=%-5d meanL=%6.2f meanK=%6.2f minK=%3d maxK=%4d | derived rG=%7.3f (L^2/k term %6.3f, k/12 term %6.3f)'
          %(Y,len(L),Lf.mean(),k.mean(),int(k.min()),int(k.max()),der,t1,t2))
    print('          L^2/k is dominated by: top-5 L^2/k =', np.sort(Lf**2/k)[-5:].round(1),
          ' sum L =', int(Lf.sum()), ' |N| =', len(u))
    out[str(Y)]=dict(derived_rG=der, t1=t1, t2=t2, meanK=float(k.mean()), meanL=float(Lf.mean()))
json.dump(out,open('diag.json','w'),indent=1)
