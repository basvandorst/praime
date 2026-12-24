# Full determinantal USp model (va_usp.py structure) per conductor type: class 1: conductors (k, even) + (4k, odd); class 3: (k, odd) + (4k, even).
# S = (A1 + A2)/2 over p = 1 mod 4; independent L-functions. Gaussian window sigma 0.1 at xc = sqrt(450000*600000).
import math, json, numpy as np
from scipy.special import digamma
from sympy import primerange
SIG = 0.1; xc = math.sqrt(450000.0 * 600000.0); x1, x2 = int(xc * math.exp(-3.5 * SIG)), int(xc * math.exp(3.5 * SIG)) + 1
def w(x): x = np.asarray(x, float); return np.exp(-0.5 * ((np.log(x) - math.log(xc)) / SIG) ** 2)
primes = np.array(list(primerange(x1, x2))); wp = w(primes); P0 = float((wp ** 2).sum()); P1 = float((wp[primes % 4 == 1] ** 2).sum())
sq = [p for p in primerange(2, int(math.isqrt(x2)) + 2) if x1 < p * p < x2]; csq = sum(0.5 * float(w(p * p)) for p in sq)
xg = np.linspace(x1, x2, 80001); dx = xg[1] - xg[0]; base = w(xg) / np.log(xg) / np.sqrt(xg); L = np.log(xg)
gam = np.linspace(0, 70, 2801); dg = gam[1] - gam[0]
Phi = np.concatenate([2 * ((base[None, :] * np.exp(1j * np.outer(gam[i:i + 200], L))).sum(1) * dx).real for i in range(0, len(gam), 200)])
def S(x):
    x = np.asarray(x, float); out = np.ones_like(x); m = np.abs(x) > 1e-12; out[m] = np.sin(np.pi * x[m]) / (np.pi * x[m]); return out
def model(q, a):
    rho = (np.log(q / math.pi) + digamma(0.25 + a / 2 + 1j * gam / 2).real) / (2 * math.pi)
    u = np.concatenate([[0], np.cumsum(0.5 * (rho[1:] + rho[:-1]) * dg)])
    W1 = 1 - S(2 * u)
    mean = float((Phi * W1 * rho).sum() * dg); diag = float((Phi ** 2 * W1 * rho).sum() * dg)
    Km = S(u[:, None] - u[None, :]) - S(u[:, None] + u[None, :])
    PP = np.outer(Phi * rho, Phi * rho) * dg * dg
    var = diag - float((PP * Km ** 2).sum())
    return var, mean, diag
edges = 0.3 * 2.0 ** (np.arange(0, 30) / 6.0); edges = edges[edges <= 9.5]; res = []
print('P0=%.1f P1=%.1f csq=%.2f' % (P0, P1, csq))
print('cols: band r | V1 V3 V1-V3 (full: var + mean^2) | V1var V3var diff (variance only) | one-level diff')
for i in range(len(edges) - 1):
    rm = math.sqrt(edges[i] * edges[i + 1]); k = rm * xc
    out = {}
    for cls, (a1, a2) in ((1, (0, 1)), (3, (1, 0))):
        v1, m1, d1 = model(k, a1); v2, m2, d2 = model(4 * k, a2)
        # E[S^2] = (v1 + v2 + (m1 + m2 + 2 csq)^2)/4 ; P_k ~ P1 = P0/2
        full = (v1 + v2 + (m1 + m2 + 2 * csq) ** 2) / 4 / P1 - 1; varonly = (v1 + v2) / 4 / P1 - 1; onelev = (d1 + d2) / 4 / P1 - 1
        out[cls] = (full, varonly, onelev, m1, m2)
    res.append(dict(lo=edges[i], hi=edges[i + 1], r=rm, V1=out[1][0], V3=out[3][0], D=out[1][0] - out[3][0], V1var=out[1][1], V3var=out[3][1], Dvar=out[1][1] - out[3][1], Done=out[1][2] - out[3][2]))
    print('[%.3f,%.3f) r=%.3f | %+.4f %+.4f %+.5f | %+.4f %+.4f %+.5f | %+.5f  means cls1 %.2f %.2f cls3 %.2f %.2f' % (edges[i], edges[i + 1], rm, out[1][0], out[3][0], out[1][0] - out[3][0], out[1][1], out[3][1], out[1][1] - out[3][1], out[1][2] - out[3][2], out[1][3], out[1][4], out[3][3], out[3][4]), flush=True)
json.dump(res, open('usp_par.json', 'w'), indent=1)
