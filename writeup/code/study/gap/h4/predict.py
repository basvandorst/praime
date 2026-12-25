"""Data-free prediction: stand-ins = random integers of the cell coprime to 97#; gaps drawn from the level-97
product law (gap/a1/lib.py); score the HL law and the product law at z = 7, 31 by Monte Carlo cross-entropy."""
import sys, json, time, numpy as np
from hl import *
import lib as a1
a = int(float(sys.argv[1])); b = int(float(sys.argv[2])); N = int(sys.argv[3]); out = sys.argv[4]
rng = np.random.default_rng(2025)
n = rng.integers(a, b, 60*N); ok = np.ones(len(n), bool)
for l in SMALL: ok &= n % l != 0
n = n[ok][:N]
T = a1.law(n, 97)                         # (N, len(D)) probabilities over even d
T = T/T.sum(1, keepdims=True)
cum = np.cumsum(T, 1); u = rng.random(N)
j = (cum < u[:, None]).sum(1); j = np.minimum(j, T.shape[1]-1)
d = a1.D[j]
res = {'cell': [a, b], 'N': int(N)}
t0 = time.time()
for z in [7, 31]:
    lh = []; lp = []; lf = []; inexact = 0
    for nn, dd in zip(n, d):
        ph, bb, ex = hl_law(int(nn), int(dd), z); pp, _ = product_law(int(nn), int(dd), z); pf = pairwise_law(int(nn), int(dd), z)
        inexact += (not ex)
        lh.append(-np.log2(max(ph, 1e-300))); lp.append(-np.log2(max(pp, 1e-300))); lf.append(-np.log2(max(pf, 1e-300)))
    lh = np.array(lh); lp = np.array(lp); lf = np.array(lf)
    r = dict(loss_hl=float(lh.mean()), se_hl=float(lh.std()/N**.5), loss_prod=float(lp.mean()), se_prod=float(lp.std()/N**.5),
             diff=float((lp-lh).mean()), se_diff=float((lp-lh).std()/N**.5), loss_first=float(lf.mean()), diff_first=float((lp-lf).mean()), inexact=int(inexact))
    res['z%d' % z] = r
    print('z=%d HL %.4f (se %.4f) prod %.4f (se %.4f) diff %.4f (se %.4f) pairwise %.4f diff_pw %.4f inexact %d [%.0fs]' %
          (z, r['loss_hl'], r['se_hl'], r['loss_prod'], r['se_prod'], r['diff'], r['se_diff'], r['loss_first'], r['diff_first'], inexact, time.time()-t0), flush=True)
json.dump(res, open(out, 'w'), indent=1)
