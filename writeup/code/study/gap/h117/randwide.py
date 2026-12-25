import numpy as np, json, sys, math
sys.argv=[sys.argv[0]]; from extremes import V
rng=np.random.default_rng(7)
for Y0 in (10**8,):
    Ys=rng.integers(Y0, 2*Y0, 2000); Vs=np.array([V(int(y)) for y in Ys],float)
    law=0.692543*Ys**(1/3)*np.log(Ys**(1/6)); r=Vs/law
    m,sd=r.mean(),r.std(ddof=1); u=(r-m)/sd
    print(json.dumps(dict(Y0=Y0, ratio_mean=float(m), ratio_sd=float(sd), umax=float(u.max()), umin=float(u.min()), kurt=float((u**4).mean()), Ymax=int(Ys[u.argmax()]), Vmax=float(Vs[u.argmax()]), sd_over_T=float((Vs-law*m).std()/ (1.5*Y0)**(1/6)))))
    json.dump(dict(Y=[int(y) for y in Ys], V=Vs.tolist()), open('rand_1e8.json','w'))
