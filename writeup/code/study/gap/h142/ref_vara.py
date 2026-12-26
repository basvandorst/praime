# gapH142 referee: own computation of a(beta') and Var(a) at R = 30 (gamma = 4/R^2, W = 1.5R + 3).
# a(beta') = smallest alpha in [0,1] at which 0 is a strict vertex of the lower hull of (k, floor(alpha + c_k)),
# c_k = -k beta' + k^2 gamma, |k| <= W (Lemma I: monotone in alpha, so a = threshold of the last needed jump).
import math, sys, json
from fractions import Fraction

def a_of(beta, gamma, W):
    ks = [k for k in range(-W, W + 1) if k != 0]
    c = {k: -k * beta + k * k * gamma for k in ks}
    fl = {k: math.floor(c[k]) for k in ks}
    frac = {k: c[k] - fl[k] for k in ks}
    # thresholds t_k = 1 - {c_k}; at alpha >= t_k the height is fl+1
    thr = sorted(((1.0 - frac[k], k) for k in ks if frac[k] > 0), key=lambda t: t[0])
    d = dict(fl)  # d_k at alpha = 0 (h_0 = 0)
    def ok():
        right = min(d[k] / k for k in ks if k > 0)
        left = max(-d[k] / (-k) for k in ks if k < 0)
        return right > left
    if ok():
        return 0.0
    for t, k in thr:
        d[k] += 1
        if ok():
            return t
    return 1.0

def var_a(R, M):
    gamma = 4.0 / (R * R); W = int(1.5 * R + 3)
    bs = [i / M for i in range(M + 1)]
    vals = [a_of(b, gamma, W) for b in bs]
    var = sum(abs(vals[i + 1] - vals[i]) for i in range(M))
    mean_len = 1.0 - sum(vals[:-1]) / M
    slopes = [(vals[i + 1] - vals[i]) * M for i in range(M)]
    return var, mean_len, max(abs(s) for s in slopes), vals

if __name__ == "__main__":
    R = float(sys.argv[1]); M = int(sys.argv[2])
    var, ml, maxslope, vals = var_a(R, M)
    gamma = 4.0 / (R * R)
    print(f"R={R} M={M} Var(a)={var:.4f} mean length={ml:.5f} c'gamma^(1/3)={0.692543094*gamma**(1/3):.5f} max|slope|~{maxslope:.1f} gamma^(-1/3)={gamma**(-1/3):.2f}")
    json.dump(dict(R=R, M=M, var=var, mean_len=ml, maxslope=maxslope), open(f"vara_R{int(R)}_M{M}.json", "w"))
