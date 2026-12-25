import numpy as np, math, json, sys
from lib import *
def s_pred(xc, z):
    """1/s = 1 + (semiprime density)/(prime density), densities 1/(ln y - 1) (li-type second order); primes q in (z, sqrt xc], partner ~ xc/q."""
    P = primes_upto(int(xc**0.5)+1); Q = P[P > z].astype(float)
    return 1.0/(1.0 + np.sum((math.log(xc)-1)/(Q*(np.log(xc/Q)-1))))
if __name__ == "__main__":
    lo, hi = int(float(sys.argv[1])), int(float(sys.argv[2])); xc=(lo+hi)/2; n_est = (hi-lo)/math.log(xc)
    pil = json.load(open("pilot.json"))
    out = {}
    for u in (2.05, 2.1, 2.2, 2.4, 2.7, 3.0):
        z = int(xc**(1.0/u)); ueff = math.log(xc)/math.log(z); s = s_pred(xc, z); sa = s_of_u(ueff)
        se_loss = pil[str(u)]['loss_sd']/math.sqrt(n_est); se_K = pil[str(u)]['K_sd']/math.sqrt(n_est)
        out[str(u)] = dict(z=z, u_eff=ueff, s=s, s_asym=sa, R=h2(s)/s, R_asym=h2(sa)/sa, EK=1/s, band_loss=2*se_loss+0.01, band_EK=2*se_K+0.005)
        print("u=%.2f z=%d  R_pred=%.4f (asym %.4f) +-%.4f   E[K]_pred=%.4f (asym %.4f) +-%.4f" % (u, z, h2(s)/s, h2(sa)/sa, out[str(u)]['band_loss'], 1/s, 1/sa, out[str(u)]['band_EK']))
    json.dump(out, open("pred_%s.json" % sys.argv[3], "w"), indent=1)
