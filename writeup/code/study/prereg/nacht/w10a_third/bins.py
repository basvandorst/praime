"""bins.py: fit the 2-, 3- and 4-cumulant models per (degree, mean bin) to the pooled distributions of bins.c and
compare the predicted number of empty classes with the observed one.  Models: M2 Bin(n,p); M3 Bin + Poi(l1);
M4 Bin + Poi(l1) + 2 Poi(l2) (l2 may be negative: then it is a formal 4-cumulant correction, flagged);
Mh = the pooled histogram itself (exact).  Also M3h: a check of how much the observed k4 differs from M3's k4.
Usage: python3 bins.py b13.txt [b14.txt ...]"""
import sys, numpy as np
from scipy.optimize import brentq

def bincum(n, p):
    q = 1 - p; return np.array([n*p, n*p*q, n*p*q*(1-2*p), n*p*q*(1-6*p*q)])
def M2(k):
    k1, k2 = k[0], k[1]
    if k1 <= 0: return 1.0
    rho = k2 / k1
    if rho >= 1: return np.exp(-k1)
    return rho ** (k1 / (1 - rho))
def M3(k):
    k1, k2, k3 = k[:3]; A = k1 - k2
    if k1 <= 0: return 1.0
    if A <= 0: return None
    p = 1 - (k2 - k3) / (2 * A)
    if not (0 < p < 1): return None
    n = A / p**2; l = k1 - n * p
    if l < 0: return None
    return (1 - p) ** n * np.exp(-l)
def M5(k):
    """Bin(n,p) + Poi(l1) + 2 Poi(l2) + 3 Poi(l3) matched to k1..k5 (formal: l2, l3 may be negative)."""
    if k[0] <= 0: return 1.0
    def solve(p):
        b = bincum5(1, p)
        A = np.array([[b[r], 1, 2**(r+1), 3**(r+1)] for r in range(4)]); x = np.linalg.solve(A, k[:4])
        return x, bincum5(x[0], p)[4] + x[1] + 32 * x[2] + 243 * x[3] - k[4]
    ps = np.linspace(0.02, 0.98, 97); rs = []
    for p in ps:
        try: rs.append(solve(p)[1])
        except np.linalg.LinAlgError: rs.append(np.nan)
    rs = np.array(rs)
    for i in range(len(ps) - 1):
        if np.isfinite(rs[i]) and np.isfinite(rs[i+1]) and rs[i] * rs[i+1] < 0:
            p = brentq(lambda p: solve(p)[1], ps[i], ps[i+1]); x, _ = solve(p); n, l1, l2, l3 = x
            if n > 0 and l1 >= 0: return (1 - p) ** n * np.exp(-l1 - l2 - l3)
    return None
def bincum5(n, p):
    q = 1 - p; return np.array([n*p, n*p*q, n*p*q*(1-2*p), n*p*q*(1-6*p*q), n*p*q*(1-2*p)*(1-12*p*q)])
def hist_cumulants(h):
    x = np.arange(len(h)); w = h / h.sum(); mu = (w*x).sum(); c = [(w*(x-mu)**r).sum() for r in range(2, 6)]
    m2, m3, m4, m5 = c; return np.array([mu, m2, m3, m4 - 3*m2**2, m5 - 10*m3*m2])
def M4(k):
    if k[0] <= 0: return 1.0, 0.0
    def solve(p):
        b = bincum(1, p)
        A = np.array([[b[0], 1, 2], [b[1], 1, 4], [b[2], 1, 8]]); x = np.linalg.solve(A, k[:3]); return x, bincum(x[0], p)[3] + x[1] + 16 * x[2] - k[3]
    ps = np.linspace(0.02, 0.98, 97); rs = []
    for p in ps:
        try: rs.append(solve(p)[1])
        except np.linalg.LinAlgError: rs.append(np.nan)
    rs = np.array(rs)
    for i in range(len(ps) - 1):
        if np.isfinite(rs[i]) and np.isfinite(rs[i+1]) and rs[i] * rs[i+1] < 0:
            p = brentq(lambda p: solve(p)[1], ps[i], ps[i+1]); x, _ = solve(p)
            n, l1, l2 = x
            if n > 0 and l1 >= 0:
                return (1 - p) ** n * np.exp(-l1 - l2), l2
    return None, None

for path in sys.argv[1:]:
    rows = np.loadtxt(path)
    D = int(rows[:, 0].min())
    print(f"{path}: D = {D}")
    print("  j  N_classes   E_obs     E_M2     E_M3     E_M4  | d_M2    clos3  clos4  clos5 | bins, bins where M4 needs l2<0 | pooled k1 rho eps3 eps4")
    for k in sorted(set(rows[:, 0].astype(int))):
        R = rows[rows[:, 0] == k]
        Eo = R[:, 7].sum(); E2 = E3 = E4 = E5 = 0.0; neg = 0; nb = 0; N = R[:, 2].sum()
        W1 = W2 = W3 = W4 = 0
        for r in R:
            n, S1, S2, S3, S4, E = r[2], r[3], r[4], r[5], r[6], r[7]
            mu = S1 / n; a2, a3, a4 = S2 / n, S3 / n, S4 / n
            m2 = a2 - mu**2; m3 = a3 - 3*mu*a2 + 2*mu**3; m4 = a4 - 4*mu*a3 + 6*mu**2*a2 - 3*mu**4
            kk = np.array([mu, m2, m3, m4 - 3*m2**2])
            if n < 50: kk = kk  # large pooled bins: plain central moments are fine
            P2 = M2(kk); P3 = M3(kk); P4, l2 = M4(kk)
            if P3 is None: P3 = P2
            if P4 is None: P4 = P3
            elif l2 < 0: neg += 1
            k5 = hist_cumulants(r[8:]); P5 = M5(k5) if r[8:][-1] == 0 else None
            if P5 is None: P5 = P4
            E2 += n * P2; E3 += n * P3; E4 += n * P4; E5 += n * P5; nb += 1
            W1 += n*kk[0]; W2 += n*kk[1]; W3 += n*kk[2]; W4 += n*kk[3]
        d2 = 1 - Eo / E2; c3 = (E2 - E3) / (E2 - Eo) if E2 != Eo else float('nan'); c4 = (E2 - E4) / (E2 - Eo) if E2 != Eo else float('nan'); c5 = (E2 - E5) / (E2 - Eo) if E2 != Eo else float('nan')
        k1, k2, k3, k4 = W1/N, W2/N, W3/N, W4/N; rho = k2/k1; b = bincum(k1/(1-rho), 1-rho)
        print(f"  {k-D}  {int(N):9d} {Eo:9.1f} {E2:9.2f} {E3:9.2f} {E4:9.2f} | {d2:+.4f}  {c3:.3f}  {c4:.3f}  {c5:.3f} | {nb:3d} {neg:3d} | {k1:.3f} {rho:.3f} {(k3-b[2])/k1:+.4f} {(k4-b[3])/k1:+.4f}")
