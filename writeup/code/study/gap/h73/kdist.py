"""Lattice-length distribution of hull edges: p_k = P(N_first - 1 = k | edge), direction-weighted by lambda^(-1/3).
Uses the closed forms (uniform-phase facts, Fubini for lambda <= 8); for lambda > 8 only k = 1 occurs (prob P_edge)."""
import numpy as np, json
from numpy.polynomial.legendre import leggauss
KMAX = 3000
def pk_phi(lam, phi):
    """array over k=0..KMAX of P(N_first-1 = k | lam, phi) (s-averaged), lam <= 8."""
    w0 = 2*np.sqrt(2*phi/lam)
    out = np.zeros(KMAX+1)
    def dist(w, weight):
        n = int(np.floor(w)); fr = w - n
        if n >= 1: out[min(n-1, KMAX)] += weight*(1-fr)
        out[min(n, KMAX)] += weight*fr
    if phi >= lam/8: dist(w0, 1.0)
    else: dist(2*np.sqrt(2*(1+phi)/lam), 1-w0)
    return out
def bps(lam):
    pts = {0.0, 1.0}
    if 0 < lam/8 < 1: pts.add(lam/8)
    for m in (0,1):
        n = 1
        while True:
            p = n*n*lam/8 - m
            if p >= 1: break
            if p > 0: pts.add(p)
            n += 1
    return sorted(pts)
x, w = leggauss(48)
def pk(lam):
    b = bps(lam); tot = np.zeros(KMAX+1)
    for a, c in zip(b[:-1], b[1:]):
        ph = (c-a)/2*x + (a+c)/2; ww = (c-a)/2*w
        for p, wt in zip(ph, ww): tot += wt*pk_phi(lam, p)
    return tot
cuts = sorted({8.0*k/(n*n) for n in range(1, 80) for k in (1,2)} | {2.0, 8.0})
cuts = [c for c in cuts if c <= 8]
LMIN = 1e-6
cuts = [LMIN, 1e-5, 1e-4, 1e-3, 1e-2, 0.1] + cuts
tot = np.zeros(KMAX+1)
for a, c in zip(cuts[:-1], cuts[1:]):
    # lambda^(-1/3) singular at 0: substitute lam = u^(3/2) -> dlam = 1.5 u^(1/2) du, lam^(-1/3) = u^(-1/2): weight 1.5
    # lam = u^6: lam^(-1/3) dlam = 6 u^3 du (no endpoint singularity)
    ua, uc = a**(1/6), c**(1/6)
    uu = (uc-ua)/2*x + (ua+uc)/2; ww = (uc-ua)/2*w
    for u, wt in zip(uu, ww): tot += wt*6*u**3*pk(u**6)
I = 2.712520
B = tot[1:].sum()   # int_0^8 lam^(-1/3) P_edge
# lambda > 8: only k = 1, mass I - B
mass = tot.copy(); mass[1] += I - B
p = mass[1:]/I
IB_from_k = np.sum(np.arange(KMAX+1)*mass)
c = 4*np.sqrt(2)/3; head = 6*c*LMIN**(1/6) - 1.5*LMIN**(2/3); A = float(np.sum(np.arange(KMAX+1)*tot)) + head; out = dict(A_0_8=A, head_below_LMIN=head, B_0_8=B, tail_k_above=float(mass[KMAX]), p_first8=[float(v) for v in p[:8]], mean_k=float(IB_from_k/I), I_B_from_k=float(IB_from_k))
json.dump(out, open('kdist.json','w'), indent=1); print(json.dumps(out, indent=1))
