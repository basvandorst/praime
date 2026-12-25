import json, numpy as np
R=[]
for x in (1000,10000,100000):
    d=json.load(open('r_%d.json'%x))
    for r in d['rows']: R.append((r['p'],r['g'],r['g2'],r['TL'] or np.nan,r['TA'] or np.nan))
R=np.array(R,float); p,g,g2,TL,TA=R.T; m=np.minimum(g,g2)
ok=np.isfinite(TL)&(p<50000)
def reg(cols,y):
    X=np.column_stack([np.ones(len(y))]+cols); c,res,_,_=np.linalg.lstsq(X,y,rcond=None); r=y-X@c
    return np.round(c,3), round(float(r.std()),3)
ly=np.log(TL[ok])
print("LOC, x=1e3,1e4 (uncensored, n=%d):"%ok.sum())
print(" log T ~ 1, log x, log g, log g2 :",reg([np.log(p[ok]),np.log(g[ok]),np.log(g2[ok])],ly))
print(" log T ~ 1, log x, log min(g,g2):",reg([np.log(p[ok]),np.log(m[ok])],ly))
print(" log T ~ 1, log(g log^2 x)      :",reg([np.log(g[ok]*np.log(p[ok])**2)],ly))
print(" log T ~ 1, log(x/g)            :",reg([np.log(p[ok]/g[ok])],ly))
print(" log T ~ 1, log(x/g2)           :",reg([np.log(p[ok]/g2[ok])],ly))
for lab,sel in (("1e3",p<5e3),("1e4",(p>5e3)&(p<5e4)),("1e5",p>5e4)):
    s=sel
    print(lab,"LOC solved %d/%d"%(np.isfinite(TL[s]).sum(),s.sum()),"median T*min(g,g2)/x %.2f"%np.nanmedian(TL[s]*m[s]/p[s]), "T*g2/x %.2f"%np.nanmedian(TL[s]*g2[s]/p[s]),"| by g2:",{int(k):round(float(np.nanmedian((TL/p)[s&(g2==k)])),2) for k in sorted(set(g2[s]))}, "| ALL median T/x %.2f"%np.nanmedian(TA[s]/p[s]) if np.isfinite(TA[s]).any() else "| ALL: none below Tmax")
