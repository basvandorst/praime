import numpy as np, json, math
from extremes import V
res=[]
for r in (2, 3, 11):
    us=[]; defs=[]
    for g in range(int(math.sqrt(1e8/r)), int(math.sqrt(1e8/r))+8):
        Y=g*g*r; n=150
        W=np.array([V(Y+k-n//2) for k in range(n) if k!=n//2],float); v=V(Y)
        us.append((v-W.mean())/W.std(ddof=1)); defs.append(v-W.mean())
    res.append(dict(r=r, g_over_Y13=g/Y**(1/3), u_mean=float(np.mean(us)), u_se=float(np.std(us,ddof=1)/math.sqrt(len(us))), deficit_mean=float(np.mean(defs)), n=len(us)))
    print(json.dumps(res[-1]))
json.dump(res, open('gsq.json','w'))
