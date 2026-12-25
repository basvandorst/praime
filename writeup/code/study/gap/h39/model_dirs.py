"""Exact-direction model: V_mod(Y) = 1 + sum over primitive (q,p') with x* in band of P_edge(lam(q,p')),
P_edge interpolated from pedge_tab.json (rotation model). Also the continuous-density value c' * Y^(1/3) ln(A/z).
Usage: model_dirs.py Y1 Y2 ...  (each Y: single value; also mean over Y..Y+K if K given as Y:K)"""
import sys, json
from math import isqrt, gcd, sqrt, log
import numpy as np
tab = json.load(open("pedge_tab.json")); L = np.array([t[0] for t in tab]); P = np.array([t[1] for t in tab])
def pedge(lam):
    lam = np.asarray(lam, float)
    out = np.interp(lam, L, P, left=1.0, right=0.0)
    return out
def vmod(Y, LMAX=200.0):
    A = isqrt(Y); z = int(round(Y ** 0.41))
    nmax = int((LMAX * sqrt(Y) / 2) ** (2 / 3)) + 1
    lams = []; nq = {}
    for q in range(1, isqrt(nmax) + 1):
        # p' range from x* in band: x* = sqrt(Y q/p') in (z, A]  =>  p' in [Y q / A^2, Y q / z^2)
        plo = max(q, (Y * q) // (A * A)); phi_ = (Y * q) // (z * z) + 1
        phi_ = min(phi_, nmax // q + 1)
        for pp in range(plo, phi_ + 1):
            if gcd(q, pp) != 1: continue
            n = q * pp; xs2 = Y * q / pp
            if not (z * z < xs2 <= A * A): continue
            lam = 2 * n ** 1.5 / sqrt(Y)
            if lam > LMAX: continue
            lams.append(lam); nq[q] = nq.get(q, 0) + 1
    lams = np.array(lams)
    V = 1 + pedge(lams).sum()
    pred = 0.692 * Y ** (1 / 3) * log(A / z)
    return dict(Y=Y, Vmod=round(float(V), 2), pred_cont=round(pred, 2), cprime_mod=round(float(V / (Y ** (1 / 3) * log(A / z))), 4),
                ndir=len(lams), qmin=min(nq), qmax=max(nq))
if __name__ == "__main__":
    out = []
    for arg in sys.argv[1:]:
        if ":" in arg:
            Y0, K = arg.split(":"); Y0 = int(float(Y0)); K = int(K)
            rs = [vmod(Y) for Y in range(Y0, Y0 + K)]
            cps = np.array([r["cprime_mod"] for r in rs])
            out.append(dict(Y0=Y0, K=K, mean_cprime_mod=round(float(cps.mean()), 4), sd=round(float(cps.std()), 4), first=rs[0]))
        else:
            out.append(vmod(int(float(arg))))
    print(json.dumps(out, indent=1))
