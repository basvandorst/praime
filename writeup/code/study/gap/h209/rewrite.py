#!/usr/bin/env python3
"""h209: independent check of section 250's weight-free rewriting of C_nar, and the l^1 masses.

Rebuilt from the definition of the narrow sum (gap/h205/window.py) without reusing h207's scripts.
Per narrow passage theta = (k, n, j):
    I        = the x of the passage (checked for being an interval of consecutive integers)
    L        = n + j/k,  c_0 = 2 sqrt(Y L) = nu u,  u = sqrt(Y),  x_* = u/sqrt(L)
    G_m      = sum_{x in I} e(-m j x / k)      (exact, from the x of the passage)
    D_m      = sin(pi m j |I| / k) / sin(pi m j / k)
    Psi      = (n + L)/sqrt(L)                 (h207's algebraic form)
    Psi_x    = 2 sqrt(L) - j x_mid/(k u)       (the same with the true midpoint)
Checks: (P1) e(m c_0) G_m = sgn(D_m) |G_m| e(m u Psi_x) exactly; (P2) the phase cost of Psi;
(P3) the l^1 masses against Y^(1/3) and mu_block; (P4) the j-derivatives of Psi.
Usage: rewrite.py Y X out.json
"""
import sys, json, math
import numpy as np

Y = int(float(sys.argv[1])); X = int(sys.argv[2]); out = sys.argv[3]
u = math.sqrt(Y)

xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64)
x2 = xs * xs
xf = xs.astype(np.float64)
W = int(1.145 * (Y / (X + 1) ** 3) ** (-1 / 3)) + 3
ks_f = np.arange(1, W + 1, dtype=np.float64)

alpha = (Y % xs) / xf
beta = (Y % x2) / x2.astype(np.float64)
gamma = Y / xf ** 3
kb = np.outer(beta, ks_f)
val = np.outer(gamma, ks_f * ks_f) + np.abs(kb - np.rint(kb))
kmin = np.argmin(val, axis=1)
mn = val[np.arange(len(xs)), kmin]
k = (kmin + 1).astype(np.int64)
a = 1.0 - mn
t = alpha - a
psi = (t - np.floor(t)) - 0.5
k1 = 0.44 * gamma ** (-1 / 6)
K0 = 1.1447 * gamma ** (-1 / 3)
nar = k > k1

# --- labels of the narrow x
kn = k[nar]
jn = np.rint(kn * beta[nar]).astype(np.int64) % kn
nn = np.rint(Y / x2[nar].astype(np.float64) - jn / kn).astype(np.int64)
xn = xs[nar]
psin = psi[nar]

# --- passages: maximal runs of narrow x with the same label (k, n, j)
lab = np.stack([kn, nn, jn], axis=1)
newrun = np.ones(len(xn), dtype=bool)
newrun[1:] = np.any(lab[1:] != lab[:-1], axis=1) | (np.diff(xn) != 1)
start = np.flatnonzero(newrun)
end = np.append(start[1:], len(xn))              # [start, end)
P = len(start)

res = dict(Y=Y, X=X, eta=round(math.log(X) / math.log(Y) - 1 / 3, 4), u=u,
           K0=[round(float(K0.max()), 2), round(float(K0.min()), 2)],
           k1=[round(float(k1.min()), 2), round(float(k1.max()), 2)],
           n_narrow_x=int(nar.sum()), n_passages=P,
           P_over_Y13=round(P / Y ** (1 / 3), 4),
           mu_block=round(float(np.sum(1.0 / xf)) * 0, 4))  # placeholder, set below

# mu_block = c' * (X^2/Y^... ) -- use the project's normalisation: vertices per block.
# The trivial scale used throughout is Y^(1/3); report against it and against sum|B|.
M = max(2, int(round((Y / (1.5 * X) ** 3) ** (-1 / 6))))
res["M_trunc"] = M

errP1 = []; dphase = []; Bex = []; G1a = []; sgnD = []
Tt_re = Tt_im = 0.0; Tf_re = Tf_im = 0.0; Tfx_re = Tfx_im = 0.0
Afull = 0.0
n_interval = 0
dj1 = []; dj2 = []; vdc = []
per_k = {}
for p in range(P):
    s, e = start[p], end[p]
    I = xn[s:e]
    kk = int(kn[s]); jj = int(jn[s]); nnn = int(nn[s])
    L = nnn + jj / kk
    c0 = 2.0 * math.sqrt(Y * L)
    xmid = 0.5 * (float(I[0]) + float(I[-1]))
    xstar = u / math.sqrt(L)
    isint = (len(I) == I[-1] - I[0] + 1)
    n_interval += int(isint)
    B = float(psin[s:e].sum())
    Bex.append(B)
    # the exact geometric sums from the x themselves
    ph = -jj * I.astype(np.float64) / kk
    G1 = complex(np.sum(np.cos(2 * np.pi * ph)), np.sum(np.sin(2 * np.pi * ph)))
    G1a.append(abs(G1))
    # D_m and the identity, m = 1, 2, 3
    for m in (1, 2, 3):
        den = math.sin(math.pi * m * jj / kk)
        Dm = (len(I) if abs(den) < 1e-14
              else math.sin(math.pi * m * jj * len(I) / kk) / den)
        phm = -m * jj * I.astype(np.float64) / kk
        Gm = complex(np.sum(np.cos(2 * np.pi * phm)), np.sum(np.sin(2 * np.pi * phm)))
        Afull += abs(Gm) / (2 * math.pi * m)
        if isint and abs(Gm) > 1e-9:
            Psi_x = 2 * math.sqrt(L) - jj * xmid / (kk * u)
            lhs = (c0 * m) % 1.0 + math.atan2(Gm.imag, Gm.real) / (2 * math.pi)
            rhs = (m * u * Psi_x) % 1.0 + (0.0 if Dm >= 0 else 0.5)
            d = (lhs - rhs) % 1.0
            errP1.append(min(d, 1 - d))
        if m == 1:
            sgnD.append(1.0 if Dm >= 0 else -1.0)
    # the three m = 1 sums
    z = complex(math.cos(2 * math.pi * (c0 % 1.0)), math.sin(2 * math.pi * (c0 % 1.0))) * G1
    Tt_re += z.real; Tt_im += z.imag
    Psi = (nnn + L) / math.sqrt(L)
    Psi_x = 2 * math.sqrt(L) - jj * xmid / (kk * u)
    sD = sgnD[-1]
    for (PP, acc) in ((Psi, 'f'), (Psi_x, 'fx')):
        ang = 2 * math.pi * ((u * PP) % 1.0)
        v = sD * abs(G1) * complex(math.cos(ang), math.sin(ang))
        if acc == 'f':
            Tf_re += v.real; Tf_im += v.imag
        else:
            Tfx_re += v.real; Tfx_im += v.imag
    dphase.append(jj * (xmid - xstar) / kk)
    # derivatives of Psi in j (P4)
    dj1.append(u * jj / (2 * kk ** 2 * L ** 1.5))
    dj2.append(u * (1 / (2 * kk ** 2 * L ** 1.5) - 3 * jj / (4 * kk ** 3 * L ** 2.5)))
    f2 = abs(dj2[-1])
    vdc.append((kk * math.sqrt(f2) + 1 / math.sqrt(f2)) / kk if f2 > 0 else 9e9)
    d = per_k.setdefault(kk, [0, 0.0, 0.0])
    d[0] += 1; d[1] += abs(G1); d[2] += abs(B)

Bex = np.array(Bex); G1a = np.array(G1a); dphase = np.array(dphase)
Y13 = Y ** (1 / 3)
res.pop("mu_block")
res.update(
    interval_share=round(n_interval / P, 4),
    P1_max_phase_err=float(f"{max(errP1):.2e}") if errP1 else None,
    P1_median_phase_err=float(f"{np.median(errP1):.2e}") if errP1 else None,
    P1_share_exact=round(float(np.mean(np.array(errP1) < 1e-9)), 4) if errP1 else None,
    P1_n_checked=len(errP1),
    P2_median_abs_dphase=round(float(np.median(np.abs(dphase))), 4),
    P2_mean_abs_dphase=round(float(np.mean(np.abs(dphase))), 4),
    P2_max_abs_dphase=round(float(np.max(np.abs(dphase))), 3),
    T_true=[round(Tt_re, 3), round(Tt_im, 3)], absT_true=round(abs(complex(Tt_re, Tt_im)), 3),
    T_free_Psi=[round(Tf_re, 3), round(Tf_im, 3)], absT_free=round(abs(complex(Tf_re, Tf_im)), 3),
    T_free_Psix=[round(Tfx_re, 3), round(Tfx_im, 3)], absT_freex=round(abs(complex(Tfx_re, Tfx_im)), 3),
    P2_rel_err_Psi=round(abs(complex(Tf_re - Tt_re, Tf_im - Tt_im)) / G1a.sum(), 4),
    P2_rel_err_Psix=round(abs(complex(Tfx_re - Tt_re, Tfx_im - Tt_im)) / G1a.sum(), 6),
    l1_G1=round(float(G1a.sum()), 2), l1_G1_over_Y13=round(float(G1a.sum()) / Y13, 4),
    l1_full=round(Afull, 2), l1_full_over_Y13=round(Afull / Y13, 4),
    l1_B=round(float(np.abs(Bex).sum()), 2), l1_B_over_Y13=round(float(np.abs(Bex).sum()) / Y13, 4),
    C_nar=round(float(Bex.sum()), 3), C_nar_over_l1B=round(float(Bex.sum()) / float(np.abs(Bex).sum()), 4),
    absT_true_over_l1G1=round(abs(complex(Tt_re, Tt_im)) / float(G1a.sum()), 4),
    absT_true_over_Y13=round(abs(complex(Tt_re, Tt_im)) / Y13, 4),
    sign_balance=[int(sum(1 for s in sgnD if s > 0)), int(sum(1 for s in sgnD if s < 0))],
    P4_dj1_min=round(float(np.min(np.abs([d for d in dj1 if d != 0]))), 2),
    P4_dj1_median=round(float(np.median(np.abs(dj1))), 2),
    P4_dj2_median=round(float(np.median(np.abs(dj2))), 2),
    P4_Y16=round(Y ** (1 / 6), 2),
    P4_vdc_share_useless=round(float(np.mean(np.array(vdc) >= 1.0)), 4),
    P4_vdc_median=round(float(np.median(vdc)), 3),
)
res["per_k"] = {str(kk): [v[0], round(v[1], 2), round(v[2], 2)] for kk, v in sorted(per_k.items())}
json.dump(res, open(out, "w"), indent=1)
pr = {kk: vv for kk, vv in res.items() if kk != "per_k"}
print(json.dumps(pr, indent=1))
