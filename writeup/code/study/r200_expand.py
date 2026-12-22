"""Round 200, the next order of the pair-truncated heuristic (model ii) at the density level.
F_ab(L) := phi^2 L (1/q) sum_h rho^2 alpha^{n_h} [1 + S_{q,0}(h) + z P1 + z^2 P2]  (-> 1 as L -> oo),
pi(x; q, (a,b)) = (1/phi^2) int F_ab(ln y) dy / ln y.
Closed form (exact in the geometric sums; derivation in LOS_CONSTANTS_22DEC.md section 4), with
G(w; H) = sum_{k>0, k = w (q)} e^{-k/H}, S_0(v; H) = sum_{h = v (q)} S_{q,0}(h) e^{-h/H}, eta = q/(phi L),
alpha = 1 - eta, z = -eta/alpha, H = -q/(phi ln alpha), eps = eps_q(a,b):
  F = (q/L) alpha^eps [ G(b-a) + S_0(b-a) + z sum_v ([(v+a,q)=1] + [(v-b,q)=1]) G(b-a-v) S_0(v)
                        + z^2 sum_v S_0(v) sum_{c: (c+a,q)=1, (c+v+a,q)=1} G(c) G(b-a-c-v) ]
(the P2 term uses that for t1 in class c and t2 - t1 = d in class v, sum over t1 of e^{-t1/H} = G(c) and the
sum over h > t2 of e^{-(h - t2)/H} = G(b-a-c-v)).  This script (1) checks the closed form against PairModel at
L = 30, 60, 120 (exact sums), (2) replaces S_0(v; H) by its asymptotic form -(phi/2q) ln H [v=0] + S_0^c(v)
(remainder dropped) and expands F numerically at large L to extract the coefficients of lnln L/L^2 and 1/L^2,
(3) converts to the li-form of LOS (c_3' = c_3 + c_1, c_4' = c_4 + c_2 - c_1), (4) estimates the dropped
remainder r(v) = lim H (S_0(v;H) - S_0^c(v)) from direct sums.  Output r200_expand.json."""
import json, math
import numpy as np
from sympy import totient
from r200_lib import PairModel, Sq_table, S0c_los, units, eps_q, c1_los, c2_los_closed

QS = (3, 4, 6, 8, 10)

def G(w, q, H):
    w = w % q
    if w == 0: w = q
    return math.exp(-w / H) / (1 - math.exp(-q / H))

def Fclosed(q, a, b, L, S0func):
    phi = int(totient(q)); eta = q / (phi * L); alpha = 1 - eta; z = -eta / alpha; H = -q / (phi * math.log(alpha))
    eps = float(eps_q(q, a, b))
    S0 = {v: S0func(v, H) for v in range(q)}
    val = G(b - a, q, H) + S0[(b - a) % q]
    for v in range(q):
        ind = (1 if math.gcd(v + a, q) == 1 else 0) + (1 if math.gcd(v - b, q) == 1 else 0)
        if ind: val += z * ind * G(b - a - v, q, H) * S0[v]
    for v in range(q):
        inner = sum(G(c, q, H) * G(b - a - c - v, q, H) for c in range(q) if math.gcd(c + a, q) == 1 and math.gcd(c + v + a, q) == 1)
        val += z * z * S0[v] * inner
    return (q / L) * alpha ** eps * val

def S0_exact_factory(q, HMAX):
    S = Sq_table(q, HMAX) - 1.0; S[0] = 0; h = np.arange(HMAX + 1)
    def f(v, H):
        sel = (h % q == v % q) & (h > 0)
        return float(np.sum(S[sel] * np.exp(-h[sel] / H)))
    return f

def S0_asym_factory(q):
    phi = int(totient(q)); Sc = {v: float(S0c_los(q, v)) for v in range(q)}
    def f(v, H):
        return Sc[v % q] - (phi / (2 * q)) * math.log(H) * (1 if v % q == 0 else 0)
    return f

out = {}
for q in QS:
    phi = int(totient(q)); U = units(q)
    HMAX = 20000
    pm = PairModel(q, HMAX); S0ex = S0_exact_factory(q, HMAX); S0as = S0_asym_factory(q)
    res = {}
    print(f"\nq = {q}")
    for a in U:
        for b in U:
            k = f"{a},{b}"
            # (1) closed form vs PairModel (exact S_0 sums)
            Ls = [30.0, 60.0, 120.0]
            dens = pm.densities(Ls, False)[(a, b)]
            Fpm = [phi ** 2 * L * d / q for L, d in zip(Ls, dens)]
            Fcl = [Fclosed(q, a, b, L, S0ex) for L in Ls]
            chk = max(abs(x - y) for x, y in zip(Fpm, Fcl))
            # (2) expansion with the asymptotic S_0: fit F - 1 - c1 l/L - c2/L = (c3 l + c4)/L^2 + (d2 l^2 + d1 l + d0)/L^3
            c1 = float(c1_los(q, a, b)); c2 = float(c2_los_closed(q, a, b))
            Lf = np.exp(np.linspace(math.log(3e3), math.log(3e6), 60)); l = np.log(Lf)
            Fv = np.array([Fclosed(q, a, b, L, S0as) for L in Lf])
            resid = Fv - 1 - c1 * l / Lf - c2 / Lf
            A = np.stack([l / Lf ** 2, 1 / Lf ** 2, l ** 2 / Lf ** 3, l / Lf ** 3, 1 / Lf ** 3], 1)
            coef, *_ = np.linalg.lstsq(A, resid, rcond=None)
            c3, c4 = coef[0], coef[1]
            fit_err = float(np.max(np.abs(A @ coef - resid) * Lf ** 2))
            # check that the 1/L coefficient of the closed form really is c2: fit with c2 free
            A2 = np.stack([1 / Lf, l / Lf ** 2, 1 / Lf ** 2, l ** 2 / Lf ** 3, l / Lf ** 3, 1 / Lf ** 3], 1)
            coef2, *_ = np.linalg.lstsq(A2, Fv - 1 - c1 * l / Lf, rcond=None)
            res[k] = dict(check_closed_vs_pairmodel=chk, c1=c1, c2=c2, c2_fit=float(coef2[0]), c3=float(c3), c4=float(c4),
                          c3_li=float(c3 + c1), c4_li=float(c4 + c2 - c1), fit_err_L2=fit_err)
            print("  (%d,%d) closed-vs-model %.1e | c1 %+.3f c2 %+.5f (fit %+.5f) | density level c3 %+.4f c4 %+.4f | li-form c3' %+.4f c4' %+.4f | fit err*L^2 %.1e"
                  % (a, b, chk, c1, c2, coef2[0], c3, c4, c3 + c1, c4 + c2 - c1, fit_err))
    # (4) remainder r(v) = H (S_0(v;H) - S_0^c(v)) from direct sums at H = 1000, 2000, 4000 (HMAX = 240000)
    S0big = S0_exact_factory(q, 240000); Sc = {v: float(S0c_los(q, v)) for v in range(q)}
    rem = {}
    for v in range(q):
        if q % 2 == 0 and v % 2: continue
        vals = []
        for H in (1000.0, 2000.0, 4000.0):
            d = S0big(v, H) - Sc[v] + (phi / (2 * q)) * math.log(H) * (1 if v == 0 else 0)
            vals.append(H * d)
        rem[v] = vals
        print("  v=%d: H (S_0 - S_0^c) at H = 1e3, 2e3, 4e3: %+.4f %+.4f %+.4f" % (v, *vals))
    out[q] = {'pairs': res, 'remainder_H_times': rem}
json.dump(out, open('r200_expand.json', 'w'), indent=1)

# ---------------------------------------------------------------- high-precision expansion (mpmath) and the c_3 formula
import mpmath as mp
mp.mp.dps = 40

def Fclosed_mp(q, a, b, L, Sc):
    phi = int(totient(q)); L = mp.mpf(L); eta = mp.mpf(q) / (phi * L); alpha = 1 - eta; z = -eta / alpha; H = -q / (phi * mp.log(alpha))
    eps = eps_q(q, a, b)
    def Gm(w):
        w = w % q
        if w == 0: w = q
        return mp.exp(-w / H) / (1 - mp.exp(-mp.mpf(q) / H))
    S0 = {v: Sc[v] - (mp.mpf(phi) / (2 * q)) * mp.log(H) * (1 if v == 0 else 0) for v in range(q)}
    val = Gm(b - a) + S0[(b - a) % q]
    for v in range(q):
        ind = (1 if math.gcd(v + a, q) == 1 else 0) + (1 if math.gcd(v - b, q) == 1 else 0)
        if ind: val += z * ind * Gm(b - a - v) * S0[v]
    for v in range(q):
        inner = mp.fsum(Gm(c) * Gm(b - a - c - v) for c in range(q) if math.gcd(c + a, q) == 1 and math.gcd(c + v + a, q) == 1)
        val += z * z * S0[v] * inner
    return (q / L) * alpha ** eps * val

def c3_formula(q, a, b):
    phi = int(totient(q)); U = units(q); d = 1 if (a - b) % q == 0 else 0
    X = -2 * Bq(q, b - a) + mp.fsum(Bq(q, u - a) + Bq(q, b - u) for u in U) / phi
    return -mp.mpf(q) / 2 * (X - eps_q(q, a, b) * (d - mp.mpf(1) / phi))

def c3_short(q, a, b):
    phi = int(totient(q)); d = 1 if (a - b) % q == 0 else 0
    return q * Bq(q, b - a) - mp.mpf(q) / phi * eps_q(q, a, b) - mp.mpf(q) / 2 * d

from r200_lib import Bq
print("\nhigh-precision expansion of the closed form (asymptotic S_0, remainder dropped):")
hp = {}
for q in QS:
    phi = int(totient(q)); U = units(q); Sc = {v: S0c_los(q, v) for v in range(q)}
    hp[q] = {}
    for a in U:
        for b in U:
            c1 = c1_los(q, a, b); c2 = c2_los_closed(q, a, b)
            Ls = [mp.mpf(10) ** e for e in np.linspace(5, 9, 25)]
            rows = []; rhs = []
            for L in Ls:
                l = mp.log(L); F = Fclosed_mp(q, a, b, L, Sc)
                rows.append([l / L ** 2, 1 / L ** 2, l ** 2 / L ** 3, l / L ** 3, 1 / L ** 3, l ** 3 / L ** 4, l ** 2 / L ** 4, l / L ** 4, 1 / L ** 4])
                rhs.append(F - 1 - c1 * l / L - c2 / L)
            A = mp.matrix(rows); y = mp.matrix(rhs)
            coef = mp.lu_solve(A.T * A, A.T * y)
            c3, c4 = coef[0], coef[1]
            f3 = c3_formula(q, a, b); s3 = c3_short(q, a, b)
            hp[q][f"{a},{b}"] = dict(c3=float(c3), c4=float(c4), c3_formula=float(f3), c3_short=float(s3), c3_li=float(c3 + c1), c4_li=float(c4 + c2 - c1))
            print("  q=%2d (%d,%d): c3 %+.8f  formula %+.8f  short %+.8f | c4 %+.8f | li-form: c3' %+.6f  c4' %+.6f" % (q, a, b, c3, f3, s3, c4, c3 + c1, c4 + c2 - c1))
out['highprec'] = hp
json.dump(out, open('r200_expand.json', 'w'), indent=1, default=str)
