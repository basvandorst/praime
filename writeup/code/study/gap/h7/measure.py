import numpy as np, math, json, sys
from lib import *
from scipy.stats import chi2 as chi2dist
lo, hi = int(float(sys.argv[1])), int(float(sys.argv[2])); tag = sys.argv[3]
pred = json.load(open("pred_%s.json" % tag)); res = {}; npass = 0; ntot = 0
for u in pred:
    pr = pred[u]; z, ueff, K = cell_K(lo, hi, float(u))
    assert z == pr['z']
    s = pr['s']; L = loss(K.astype(float), s); ml = float(L.mean()); EK = float(K.mean())
    okL = abs(ml - pr['R']) <= pr['band_loss']; okK = abs(EK - pr['EK']) <= pr['band_EK']; okA = abs(ml - pr['R_asym']) <= 0.04
    line = "u=%s n=%d loss %.4f pred %.4f (band %.4f) %s | E[K] %.4f pred %.4f (band %.4f) %s | asym R %.4f %s" % (u, len(K), ml, pr['R'], pr['band_loss'], "PASS" if okL else "FAIL", EK, pr['EK'], pr['band_EK'], "PASS" if okK else "FAIL", pr['R_asym'], "PASS" if okA else "FAIL")
    npass += okL + okK + okA; ntot += 3
    r = dict(n=int(len(K)), loss=ml, EK=EK, okL=bool(okL), okK=bool(okK), okA=bool(okA), hist=[int(np.sum(K==k)) for k in range(1,8)]+[int(np.sum(K>=8))])
    if u in ("2.2", "2.7"):
        obs = np.array(r['hist'], float); exp = len(K)*np.array([s*(1-s)**(k-1) for k in range(1,8)] + [(1-s)**7])
        m = exp >= 5; chi = float(np.sum((obs[m]-exp[m])**2/exp[m])); dof = int(m.sum()-1); p = float(chi2dist.sf(chi, dof))
        okG = p > 0.01; npass += okG; ntot += 1; r.update(chi2=chi, dof=dof, p=p, okG=bool(okG))
        line += " | chi2 %.1f/%d p=%.3f %s" % (chi, dof, p, "PASS" if okG else "FAIL")
    print(line); res[u] = r
print("TOTAL %d/%d" % (npass, ntot)); json.dump(res, open("meas_%s.json" % tag, "w"), indent=1)
