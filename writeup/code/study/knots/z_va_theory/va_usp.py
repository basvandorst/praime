# Model predictions for V_A(r): Katz-Sarnak USp two-level density (with exact mean density), Poisson zeros, and unitary (no S(u+u') term).
import math, json, numpy as np
from scipy.special import digamma
from sympy import primerange
SIG = 0.1; xc = 27712.8; x1, x2 = int(xc * math.exp(-3.5 * SIG)), int(xc * math.exp(3.5 * SIG)) + 1
def w(x): x = np.asarray(x, float); return np.exp(-0.5 * ((np.log(x) - math.log(xc)) / SIG) ** 2)
primes = np.array(list(primerange(x1, x2))); wp = w(primes); P0 = float((wp ** 2).sum())
sq = [p for p in primerange(2, int(math.isqrt(x2)) + 2) if x1 < p * p < x2]; csq = sum(0.5 * float(w(p * p)) for p in sq)
xg = np.linspace(x1, x2, 60001); dx = xg[1] - xg[0]; base = w(xg) / np.log(xg) / np.sqrt(xg); L = np.log(xg)
gam = np.linspace(0, 70, 2801); dg = gam[1] - gam[0]
Phi = np.concatenate([2 * ((base[None, :] * np.exp(1j * np.outer(gam[i:i + 200], L))).sum(1) * dx).real for i in range(0, len(gam), 200)])
def S(x):
    x = np.asarray(x, float); out = np.ones_like(x); m = np.abs(x) > 1e-12; out[m] = np.sin(np.pi * x[m]) / (np.pi * x[m]); return out
def model(k, a):
    rho = (np.log(k / math.pi) + digamma(0.25 + a / 2 + 1j * gam / 2).real) / (2 * math.pi)
    u = np.concatenate([[0], np.cumsum(0.5 * (rho[1:] + rho[:-1]) * dg)])
    W1 = 1 - S(2 * u)
    mean_usp = float((Phi * W1 * rho).sum() * dg)
    diag_usp = float((Phi ** 2 * W1 * rho).sum() * dg)
    Km = S(u[:, None] - u[None, :]) - S(u[:, None] + u[None, :]); Ku = S(u[:, None] - u[None, :])
    PP = np.outer(Phi * rho, Phi * rho) * dg * dg
    var_usp = diag_usp - float((PP * Km ** 2).sum())
    var_poi = float((Phi ** 2 * rho).sum() * dg); mean_poi = float((Phi * rho).sum() * dg)
    var_uni = var_poi - float((PP * Ku ** 2).sum())
    # A = -sum Phi - c  ->  E[A^2] = Var + (mean + c)^2
    out = {}
    for name, var, mean in [('usp', var_usp, mean_usp), ('poisson', var_poi, mean_poi), ('unitary', var_uni, mean_poi)]:
        out[name] = (var + (mean + csq) ** 2) / P0 - 1
        out[name + '_var'] = var / P0; out[name + '_mean'] = -(mean + csq)
    return out
edges = np.geomspace(0.02, 9.0, 25); res = []
print('P0=%.1f csq=%.2f; columns: r_mid  V_usp  V_poisson  V_unitary  | usp var/P0, usp mean of A' % (P0, csq))
for i in range(len(edges) - 1):
    rm = math.sqrt(edges[i] * edges[i + 1]); k = rm * xc
    m0 = model(k, 0); m1 = model(k, 1); avg = {key: 0.5 * (m0[key] + m1[key]) for key in m0}
    res.append(dict(lo=edges[i], hi=edges[i + 1], r=rm, **avg))
    print(' [%.3f,%.3f) r=%.3f  %+.4f  %+.4f  %+.4f  | %.4f  %+.2f' % (edges[i], edges[i + 1], rm, avg['usp'], avg['poisson'], avg['unitary'], avg['usp_var'], avg['usp_mean']))
json.dump(res, open('va_usp.json', 'w'))
