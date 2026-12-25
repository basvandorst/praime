import numpy as np, math, json, sys
from lib import *
def s_pred(lo, hi):
    """returns function z -> s: 1/s = 1 + (expected rough composites)/(expected primes) in [lo,hi):
    composites q*q2, q prime in (z, sqrt hi), q2 prime >= q in [lo/q, hi/q), density 1/ln(xc/q); primes L/ln xc. No prime of the cell is read."""
    xc = (lo+hi)/2; L = hi-lo; Pr = primes_upto(int(hi**0.5)+1)
    def s(z):
        Q = Pr[Pr > z].astype(float)
        length = np.maximum(0.0, hi/Q - np.maximum(lo/Q, Q))
        comp = np.sum(length/np.log(xc/Q)); pr = L/math.log(xc)
        return 1.0/(1.0 + comp/pr)
    return s
if __name__ == "__main__":
    lo, hi = int(float(sys.argv[1])), int(float(sys.argv[2])); xc=(lo+hi)/2; n_est=(hi-lo)/math.log(xc)
    pil = json.load(open("pilot.json")); sf = s_pred(lo, hi); out = {}
    for u in (2.05, 2.1, 2.2, 2.4, 2.7, 3.0):
        z = int(xc**(1.0/u)); ueff = math.log(xc)/math.log(z); s = sf(z); sa = s_of_u(ueff)
        bl = 2*pil[str(u)]['loss_sd']/math.sqrt(n_est)+0.01; bk = 2*pil[str(u)]['K_sd']/math.sqrt(n_est)+0.005
        out[str(u)] = dict(z=z, u_eff=ueff, s=s, s_asym=sa, R=h2(s)/s, R_asym=h2(sa)/sa, EK=1/s, band_loss=bl, band_EK=bk)
        print("u=%.2f z=%d R_pred=%.4f (asym %.4f) +-%.4f  E[K]_pred=%.4f (asym %.4f) +-%.4f" % (u, z, h2(s)/s, h2(sa)/sa, bl, 1/s, 1/sa, bk))
    json.dump(out, open("pred_%s.json" % sys.argv[3], "w"), indent=1)
