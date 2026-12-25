# Direction-exact model with exact per-direction means (ebar.py), hybrid in p':
#   q <= Q0: every primitive (q, p') with slope p'/q in [smin, smax] enumerated;  q > Q0: the p'-sum replaced by
#   (phi(q)/q) * integral, written with the cumulative weighted integral H(lam) = int_0^lam l^(-1/3) f(l) dl.
#   B_model(N) = sum_v Ebar(lam_v), V_model(N) = sum_v P_edge(lam_v), lam_v = 2 (q p')^(3/2)/sqrt N.
#   Band: x in [xmin, A], xmin = 2 icbrt(2N)+1 (the C code's band), slope s = N/x^2 in [smin, smax].
import numpy as np, json, sys
from math import isqrt, log, pi, gcd
from ebar import ebar, pedge_fast
from scipy.integrate import quad

def icbrt(n):
    r = round(n ** (1 / 3))
    while r ** 3 > n: r -= 1
    while (r + 1) ** 3 <= n: r += 1
    return r

def phi_table(n):
    ph = np.arange(n + 1)
    for p in range(2, n + 1):
        if ph[p] == p:
            ph[p::p] -= ph[p::p] // p
    return ph

# cumulative weighted integrals on a log grid (lam from 1e-14 to 1e6), exact head below the grid start
LG = np.exp(np.linspace(log(1e-14), log(1e6), 4001))
def _cum(f, head):
    vals = np.empty_like(LG)
    vals[0] = head(LG[0])
    for i in range(1, len(LG)):
        a, b = LG[i - 1], LG[i]
        vals[i] = vals[i - 1] + quad(lambda u: 6 * u ** 3 * float(f(u ** 6)), a ** (1 / 6), b ** (1 / 6), epsabs=1e-13, epsrel=1e-11)[0]
    return vals
# heads: Ebar ~ (4 sqrt2/3) lam^-1/2 - 1 + ...: int_0^l l^-1/3 (c l^-1/2 - 1) = 6 c l^(1/6) - 1.5 l^(2/3); Pedge ~ 1 - lam/4
CE = 4 * 2 ** 0.5 / 3
HB = _cum(ebar, lambda l: 6 * CE * l ** (1 / 6) - 1.5 * l ** (2 / 3) + (1.5 / 24) * l ** (5 / 3) * 0)  # the lam/24 term negligible at 1e-14
HV = _cum(pedge_fast, lambda l: 1.5 * l ** (2 / 3) - (3 / 16) * l ** (5 / 3))
def H(tab, lam):
    lam = np.asarray(lam, float)
    return np.interp(np.log(np.clip(lam, LG[0], LG[-1])), np.log(LG), tab) + np.where(lam > LG[-1], 2 * (LG[-1] ** (-4 / 3) - lam ** (-4 / 3)), 0.0)

def model(N, Q0=12, Lam=2000.0):
    xmin = 2 * icbrt(2 * N) + 1; A = isqrt(N)
    smin = N / A ** 2; smax = N / xmin ** 2
    rootN = N ** 0.5
    nmax = (Lam * rootN / 2) ** (2 / 3)          # q p' <= nmax  <=> lam <= Lam
    qmax = int((nmax / smin) ** 0.5) + 1
    B = 0.0; V = 0.0; ndir = 0
    for q in range(1, Q0 + 1):
        plo = int(np.ceil(smin * q)); phi_ = min(int(smax * q), int(nmax // q))
        if phi_ < plo: continue
        for c0 in range(plo, phi_ + 1, 2000000):
            p = np.arange(c0, min(phi_, c0 + 1999999) + 1)
            if q > 1: p = p[np.gcd(p, q) == 1]
            lam = 2.0 * (q * p.astype(float)) ** 1.5 / rootN
            B += ebar(lam).sum(); V += pedge_fast(lam).sum(); ndir += len(p)
    ph = phi_table(qmax)
    qs = np.arange(Q0 + 1, qmax + 1, dtype=float)
    lam_lo = 2.0 * (qs ** 2 * smin) ** 1.5 / rootN
    lam_hi = np.minimum(2.0 * (qs ** 2 * smax) ** 1.5 / rootN, Lam)
    ok = lam_hi > lam_lo
    # sum_{p'} f(lam) ~ (phi(q)/q) * int f dp',  dp' = (2/3) (rootN/2)^(2/3) q^-1 lam^-1/3 dlam
    pref = (2 / 3) * (rootN / 2) ** (2 / 3) * ph[Q0 + 1:qmax + 1] / qs ** 2
    B += np.sum(np.where(ok, pref * (H(HB, lam_hi) - H(HB, lam_lo)), 0.0))
    V += np.sum(np.where(ok, pref * (H(HV, lam_hi) - H(HV, lam_lo)), 0.0))
    Omega = (2 * N) ** (1 / 3) * log(A / xmin)
    tail = (2 / pi ** 2) * Omega * (2 * Lam ** (-4 / 3) + (16 / 5) * Lam ** (-10 / 3))
    IB = 11.357675; I = 2.7125216978
    cB = 2 ** (1 / 3) * 2 * IB / pi ** 2; cV = 2 ** (1 / 3) * 2 * I / pi ** 2
    return dict(N=N, xmin=xmin, A=A, lnAz=log(A / xmin), ndir_small=ndir, qmax=qmax,
                B_model=B + tail, V_model=V + tail, B_law=cB * N ** (1 / 3) * log(A / xmin), V_law=cV * N ** (1 / 3) * log(A / xmin),
                B_over_N13=(B + tail) / N ** (1 / 3), V_over_N13=(V + tail) / N ** (1 / 3))

if __name__ == '__main__':
    out = []
    for a in sys.argv[1:]:
        N = int(float(a))
        r = model(N); r['fB'] = r['B_model'] / r['B_law']; r['fV'] = r['V_model'] / r['V_law']
        print(json.dumps(r), flush=True); out.append(r)
    json.dump(out, open('model_out.json', 'w'))
