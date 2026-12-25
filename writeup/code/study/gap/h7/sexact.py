import numpy as np, math, json, sys
from lib import *
def s_exact(xc, z):
    """rough density / prime density near xc: 1 + sum over primes q in (z, sqrt xc] of ln xc / (q ln(xc/q)) (products q*q2 with q2 > q prime, q2 ~ xc/q, density 1/ln(xc/q)); squares q^2 counted via q2 >= q."""
    P = primes_upto(int(xc**0.5)+1); Q = P[P > z].astype(float)
    return 1.0/(1.0 + np.sum(math.log(xc)/(Q*np.log(xc/Q))))
lo, hi = int(float(sys.argv[1])), int(float(sys.argv[2])); xc=(lo+hi)/2
d = json.load(open(sys.argv[3]+".json"))
for u in d:
    z = d[u]['z']; se = s_exact(xc, z); sa = d[u]['s']
    print("u=%s  s_asym=%.5f s_exact=%.5f  1/s: %.4f %.4f  E[K] meas %.4f | R: %.4f %.4f loss meas %.4f" % (u, sa, se, 1/sa, 1/se, d[u]['EK'], h2(sa)/sa, h2(se)/se, d[u]['loss']))
