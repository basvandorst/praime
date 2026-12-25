import numpy as np, math, json, sys
from lib import *
lo, hi = int(float(sys.argv[1])), int(float(sys.argv[2])); tag = sys.argv[3]
out = {}
for u in (2.05, 2.1, 2.2, 2.4, 2.7, 3.0):
    z, ueff, K = cell_K(lo, hi, u)
    s = s_of_u(ueff); L = loss(K.astype(float), s)
    # chi-square geometric, bins k=1..7 and k>=8
    obs = np.array([np.sum(K==k) for k in range(1,8)] + [np.sum(K>=8)], float)
    exp = len(K)*np.array([s*(1-s)**(k-1) for k in range(1,8)] + [(1-s)**7])
    m = exp >= 5; chi = float(np.sum((obs[m]-exp[m])**2/exp[m])); dof = int(m.sum()-1)
    out[str(u)] = dict(z=z, u_eff=ueff, n=int(len(K)), s=s, R=R_of_u(ueff), loss=float(L.mean()), loss_sd=float(L.std()),
                       EK_pred=1/s, EK=float(K.mean()), K_sd=float(K.std()), chi2=chi, dof=dof, maxK=int(K.max()))
    print("u=%.2f z=%d u_eff=%.4f n=%d  R=%.4f loss=%.4f (sd %.3f)  1/s=%.4f E[K]=%.4f  chi2=%.1f/dof %d maxK %d" % (u, z, ueff, len(K), out[str(u)]['R'], L.mean(), L.std(), 1/s, K.mean(), chi, dof, K.max()))
json.dump(out, open(tag+".json","w"), indent=1)
