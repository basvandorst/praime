import numpy as np, json, sys, math
sys.argv=[sys.argv[0]]; from extremes import V, hull_pts
out=[]
for m0 in (1000, 3162, 10000, 31623):
    us=[]; defs=[]
    for m in range(m0, m0+6):
        Y=m*m; n=200 if m0<20000 else 120
        W=np.array([V(Y+k-n//2) for k in range(n) if k!=n//2],float)
        v=V(Y); defs.append(v-W.mean()); us.append((v-W.mean())/W.std(ddof=1))
    d=np.mean(defs); out.append(dict(m0=m0, Y=m0*m0, deficit_mean=float(d), deficit_se=float(np.std(defs,ddof=1)/math.sqrt(len(defs))), u_mean=float(np.mean(us)), Y12=(m0*m0)**(1/12), deficit_over_Y12=float(d/(m0*m0)**(1/12)), T=(m0*m0)**(1/6)))
    print(json.dumps(out[-1]))
# local structure: vertices with x in [m-3sqrt m, m] for Y=m^2 vs Y=m^2+7, m=10000
m=10000
for Y in (m*m, m*m+7, m*m-7):
    H=hull_pts(Y); L=int(3*math.sqrt(m))
    loc=[p for p in H if m-L<=p[0]<=m]; print(Y, 'vertices in [m-3sqrt m, m]:', len(loc), 'expected c Y^(1/3)/x * L = %.1f'%(0.692543*Y**(1/3)/m*L))
json.dump(out, open('squares.json','w'))
