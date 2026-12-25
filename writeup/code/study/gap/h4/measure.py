"""Measure log-loss (bits/gap) of the HL law, the product law and the first-order law on a cell."""
import sys, json, time, numpy as np
from hl import *
a = int(float(sys.argv[1])); b = int(float(sys.argv[2])); step = int(sys.argv[3]); out = sys.argv[4]
ZS = [7, 31]
P, G = cell_primes(a, b)
P = P[::step]; G = G[::step]
res = {'cell': [a, b], 'step': step, 'n': int(len(P))}
t0 = time.time()
for z in ZS:
    lh = []; lp = []; lf = []; nb = []; inexact = 0
    for p, g in zip(P, G):
        ph, bb, ex = hl_law(int(p), int(g), z)
        pp, _ = product_law(int(p), int(g), z)
        pf = pairwise_law(int(p), int(g), z)
        if not ex: inexact += 1
        lh.append(-np.log2(max(ph, 1e-300))); lp.append(-np.log2(max(pp, 1e-300))); lf.append(-np.log2(max(pf, 1e-300))); nb.append(bb)
    lh = np.array(lh); lp = np.array(lp); lf = np.array(lf)
    r = dict(loss_hl=float(lh.mean()), se_hl=float(lh.std()/len(lh)**.5), loss_prod=float(lp.mean()), se_prod=float(lp.std()/len(lp)**.5),
             diff=float((lp-lh).mean()), se_diff=float((lp-lh).std()/len(lh)**.5), loss_first=float(lf.mean()), diff_first=float((lp-lf).mean()),
             maxB=int(max(nb)), meanB=float(np.mean(nb)), inexact=inexact)
    res['z%d' % z] = r
    print('z=%d n=%d HL %.4f (se %.4f) prod %.4f (se %.4f) diff prod-HL %.4f (se %.4f) pairwise %.4f diff prod-pw %.4f  maxB %d meanB %.2f inexact %d  [%.0fs]' %
          (z, len(lh), r['loss_hl'], r['se_hl'], r['loss_prod'], r['se_prod'], r['diff'], r['se_diff'], r['loss_first'], r['diff_first'], r['maxB'], r['meanB'], inexact, time.time()-t0), flush=True)
json.dump(res, open(out, 'w'), indent=1)
