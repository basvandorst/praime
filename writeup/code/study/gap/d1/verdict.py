import json, numpy as np
def load(x):
    d=json.load(open('r_%d.json'%x)); return np.array([(r['p'],r['g'],r['g2'],r['TL'] or np.nan,r['TA'] or np.nan) for r in d['rows']],float).T
p,g,g2,TL,TA=load(40000)
print("C1 ALL solved %d/50, median T/x %.2f"%(np.isfinite(TA).sum(),np.nanmedian(TA/p)))
print("C2 LOC solved %d/50, median T/x %.2f"%(np.isfinite(TL).sum(),np.nanmedian(TL/p)))
print("C3 LOC median T*g2/x %.2f"%np.nanmedian(TL*g2/p))
P=np.concatenate([load(x) for x in (1000,10000,40000)],axis=1); p,g,g2,TL,TA=P
X=np.column_stack([np.ones(len(p)),np.log(p),np.log(g),np.log(g2)]); c=np.linalg.lstsq(X,np.log(TL),rcond=None)[0]
print("C4 exponents x %.3f g %.3f g2 %.3f"%tuple(c[1:]))
p,g,g2,TL,TA=load(200000)
print("C5 ALL solved %d/50"%np.isfinite(TA).sum())
print("C6 LOC solved %d/50, g2 of solved"%np.isfinite(TL).sum(), sorted(g2[np.isfinite(TL)]), "plan law g log^2 x median %.0f vs Tmax 74000"%np.median(g*np.log(p)**2))
