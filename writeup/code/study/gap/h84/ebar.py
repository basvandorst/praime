# Exact per-direction means of the lattice-line model (h42 convention):
#   P_edge(lam) = P(first non-empty line holds >= 2 points),  Ebar(lam) = E[(N_first - 1)^+]  (hull steps per direction).
# Closed forms: lam <= 8 from h73 (Fubini over the shift s), lam > 8 from h81 (Ebar = P_edge there, h73 (c)).
import numpy as np
from math import sqrt, log, pi

SQ2 = sqrt(2.0)

def G(mu):
    # G(mu) = int_0^1 (1 - sqrt t)(sqrt(t + mu) - 1) dt, elementary (h73 section 2)
    mu = np.asarray(mu, float)
    J = (2 + mu) / 4 * np.sqrt(1 + mu) - mu**2 / 8 * np.log(2 + mu + 2 * np.sqrt(1 + mu)) - (-(mu**2 / 8) * np.log(mu))
    return (2 / 3) * ((1 + mu)**1.5 - mu**1.5) - 1 / 3 - J

def pedge_big(lam):
    # lam >= 8 (h81): e = 8/lam
    lam = np.asarray(lam, float)
    e = 8.0 / lam
    ee = np.where(e < 2e-3, 0.5, e)   # placeholder to avoid cancellation; replaced by the series below
    sp, sm = np.sqrt(1 + ee), np.sqrt(1 - ee)
    closed = (sp - sm) / (6 * ee) + 5 * (sp + sm) / 12 - 1 + (ee / 4) * np.log((1 + sp) / (1 + sm))
    # series (h81, exact): 8/(3 l^2) + 32/(3 l^4) + 768/(5 l^6) + 73216/(21 l^8)
    ser = 8 / (3 * lam**2) + 32 / (3 * lam**4) + 768 / (5 * lam**6) + 73216 / (21 * lam**8)
    return np.where(e < 2e-3, ser, closed)

def _pedge_small_scalar(lam):
    # lam <= 8: int_{lam/8}^1 min(W0 - 1, 1) dphi + (lam/8) int_0^1 (1 - sqrt t) min(sqrt(t + 8/lam) - 1, 1) dt
    from scipy.integrate import quad
    a = lam / 8
    f1 = lambda phi: min(2 * sqrt(2 * phi / lam) - 1, 1.0)
    # kink where W0 = 2: phi = lam/2
    pts1 = [a, min(lam / 2, 1.0), 1.0]
    s1 = 0.0
    for lo, hi in zip(pts1[:-1], pts1[1:]):
        if hi > lo:
            s1 += quad(f1, lo, hi, epsabs=1e-13, epsrel=1e-13)[0]
    mu = 8 / lam
    f2 = lambda t: (1 - sqrt(t)) * min(sqrt(t + mu) - 1, 1.0)
    tk = 4 - mu  # sqrt(t+mu) = 2
    pts2 = [0.0] + ([tk] if 0 < tk < 1 else []) + [1.0]
    s2 = 0.0
    for lo, hi in zip(pts2[:-1], pts2[1:]):
        s2 += quad(f2, lo, hi, epsabs=1e-13, epsrel=1e-13)[0]
    return s1 + a * s2

def pedge(lam):
    lam = np.asarray(lam, float)
    out = np.empty_like(lam)
    m1 = lam <= 2; m2 = (lam > 2) & (lam <= 8); m3 = lam > 8
    out[m1] = 1 - lam[m1] / 4
    if m2.any():
        out[m2] = [_pedge_small_scalar(float(l)) for l in lam[m2]]
    if m3.any():
        out[m3] = pedge_big(lam[m3])
    return out

def ebar(lam):
    lam = np.asarray(lam, float)
    out = np.empty_like(lam)
    m = lam <= 8
    l = lam[m]
    out[m] = (4 * SQ2 / 3) * l**-0.5 - 1 + l / 24 + (l / 8) * G(8 / l)
    out[~m] = pedge_big(lam[~m])
    return out

# tabulated P_edge on (2, 8] for speed
_tab_l = np.exp(np.linspace(log(2.0), log(8.0), 400))
_tab_p = None
def pedge_fast(lam):
    global _tab_p
    if _tab_p is None:
        _tab_p = np.array([_pedge_small_scalar(float(l)) for l in _tab_l])
    lam = np.asarray(lam, float)
    out = np.empty_like(lam)
    m1 = lam <= 2; m2 = (lam > 2) & (lam <= 8); m3 = lam > 8
    out[m1] = 1 - lam[m1] / 4
    out[m2] = np.interp(np.log(lam[m2]), np.log(_tab_l), _tab_p)
    out[m3] = pedge_big(lam[m3])
    return out

if __name__ == '__main__':
    from scipy.integrate import quad
    # checks against h73 / h76 / h81
    for l, ref in [(0.01, 17.868), (0.1, 5.0002), (0.5, 1.7508), (1, 1.0056), (2, 0.5061), (4, 0.1953), (7, 0.0620), (8, 0.0453)]:
        print('Ebar', l, float(ebar(l)), ref)
    for l, ref in [(10, 0.027937355636833), (100, 2.66773487283e-4), (1000, 2.66667733349e-6)]:
        print('Pedge', l, float(pedge(l)), ref)
    print('Pedge(3)', float(pedge(3.0)), 0.3038044317, 'Pedge(5)', float(pedge(5.0)), 0.1299334182)
    # direct check of G against quad
    for mu in [1.0, 2.0, 8.0]:
        g = quad(lambda t: (1 - sqrt(t)) * (sqrt(t + mu) - 1), 0, 1, epsabs=1e-13)[0]
        print('G', mu, float(G(mu)), g)
    # I and I_B by quadrature with the lam^(-1/3) weight (lam = u^6)
    def Iw(f, lo, hi):
        return quad(lambda u: 6 * u**5 * u**-2 * float(f(u**6)), lo**(1/6), hi**(1/6), epsabs=1e-12, epsrel=1e-12, limit=400)[0]
    L = 4096.0
    tail = 2 * L**(-4/3) + (16/5) * L**(-10/3)
    I = Iw(pedge, 1e-30, 2) + Iw(pedge, 2, 8) + Iw(pedge, 8, L) + tail
    IB = Iw(ebar, 1e-30, 8) + Iw(ebar, 8, L) + tail
    print('I  =', I, '(h81: 2.71252169779288)')
    print('I_B=', IB, '(h73: 11.357673)')
    print("c'_B =", 2**(1/3) * 2 * IB / pi**2, "c' =", 2**(1/3) * 2 * I / pi**2)
