#!/usr/bin/env python3
"""h169: numerical check of the Lemma 'L^1 of the pair total' (Farey route of Theorem K).

Part A (exact, gamma = 1e-6): the moments of the primitive depth N(t, beta') below T0:
   int N, int C(N,2), int C(N,2)^2 = int C(N,2) + 6 int C(N,3), int C(N,3), union, rho.
   Grid in beta', exact algebra in t (as h159/h164). Units gamma^(1/3).
Part B (smoothed, gamma = 1e-3): the pair total P~ = sum over primitive Farey-neighbour pieces of the
   product of five Beurling-Selberg interval majorants of degree N = 1/delta, delta = eps*rho, on a
   (t, beta') grid; checks P~ >= C2 >= m~ (minorant total), the smoothing error ||P~ - C2||_1 / (eps rho),
   the sup of the error total D = sum_p (M_p - m_p), ||P~||_2^2 against ||C2||_2^2, the FFT support
   against the box |r| <= 5N, |R| <= 4 N K0, and the coefficient L^1 against sqrt(|B| ||P~||_2^2).
"""
import json, sys, time
import numpy as np
from math import gcd
from scipy.special import polygamma

OUT = '/tmp/claude-1000/s/369893850648/scratchpad/gapH169/l2lemma_check.json'
res = {}

# ---------- Beurling's function B and the interval majorant / minorant ----------
def beurling(x):
    """B(x) = (sin pi x/pi)^2 (sum_{n>=0}(x-n)^-2 - sum_{n>=1}(x+n)^-2 + 2/x)
       = 1 + (2 sin^2 pi x/pi^2)(1/x - psi'(1+x))        (x > 0)
       = -1 + (2 sin^2 pi x/pi^2)(psi'(|x|) - 1/|x|)     (x < 0)   [reflection of psi']."""
    x = np.asarray(x, float)
    out = np.empty_like(x)
    s2 = (np.sin(np.pi * x) / np.pi) ** 2 * 2.0
    pos = x > 0
    xp = x[pos]; xn = np.where(x[~pos] == 0, 1.0, -x[~pos])
    out[pos] = 1.0 + s2[pos] * (1.0 / xp - polygamma(1, 1.0 + xp))
    out[~pos] = -1.0 + s2[~pos] * (polygamma(1, xn) - 1.0 / xn)
    out[x == 0] = 1.0
    return out

# table for fast evaluation; beyond |x| > L use the asymptotic sgn(x) + sin^2(pi x)/(pi x)^2
L = 400.0
tab_x = np.linspace(-L, L, 2 * int(L) * 2000 + 1)   # step 5e-4
tab_B = beurling(tab_x)
def B(x):
    x = np.asarray(x, float)
    y = np.interp(x, tab_x, tab_B)
    far = np.abs(x) > L
    if far.any():
        xf = x[far]
        y[far] = np.sign(xf) + (np.sin(np.pi * xf) / (np.pi * xf)) ** 2
    return y

def Vplus(w, a, b, N):   # majorant of 1_[a,b](w), degree N (spectrum in [-N, N])
    return 0.5 * (B(N * (w - a)) + B(N * (b - w)))
def Vminus(w, a, b, N):  # minorant
    return -0.5 * (B(N * (a - w)) + B(N * (w - b)))

# constants of B
xx = np.linspace(-30, 30, 600001)
Bx = beurling(xx)
supB = float(Bx.max());
sup_Bsum = float((Bx + beurling(-xx)).max())
# tail check: B(x) - sgn(x) <= 1/(pi^2 x^2) for |x| >= 1 ?
mask = np.abs(xx) >= 1
tail_ratio = float(((Bx - np.sign(xx)) * (np.pi * xx) ** 2)[mask].max())
res['beurling'] = dict(sup_B=supB, sup_B_plus_Bminus=sup_Bsum, max_tail_ratio_abs_x_ge_1=tail_ratio,
                       int_B_minus_sgn_num=float(np.trapezoid(Bx - np.sign(xx), xx)))
print('B: sup', supB, 'sup B(y)+B(-y)', sup_Bsum, 'tail ratio', tail_ratio)

# ---------- Part A: exact moments ----------
def moments(gamma, nb=2_000_000, seed=1, chunk=100_000):
    T0 = (1.5) ** (2 / 3) * gamma ** (1 / 3)
    K0 = (1.5) ** (1 / 3) * gamma ** (-1 / 3)
    ks = np.arange(1, int(np.ceil(K0)) + 1)
    rng = np.random.default_rng(seed)
    acc = dict(N=0.0, C2=0.0, C2sq=0.0, C3=0.0, union=0.0, maxdepth=0)
    for s in range(0, nb, chunk):
        beta = (np.arange(s, min(nb, s + chunk)) + rng.random()) / nb
        kb = np.outer(beta, ks)                       # (chunk, K)
        j = np.rint(kb)
        prim = np.gcd(j.astype(np.int64), ks[None, :]) == 1
        m = ks[None, :] ** 2 * gamma + np.abs(kb - j)
        m = np.where(prim, m, np.inf)
        m.sort(axis=1)
        m1, m2, m3 = m[:, 0], m[:, 1], m[:, 2]
        p1, p2, p3 = np.clip(T0 - m1, 0, None), np.clip(T0 - m2, 0, None), np.clip(T0 - m3, 0, None)
        depth4 = np.clip(T0 - m[:, 3], 0, None)
        acc['maxdepth'] = max(acc['maxdepth'], int((depth4 > 0).sum()))
        acc['N'] += (p1 + p2 + p3).sum()
        acc['C2'] += (p2 + 2 * p3).sum()           # int C(N,2) dt
        acc['C2sq'] += (p2 - p3 + 9 * p3).sum()    # C2^2 = 1 on N=2, 9 on N=3
        acc['C3'] += p3.sum()
        acc['union'] += p1.sum()
    u = gamma ** (1 / 3)
    out = {k: v / nb / u for k, v in acc.items() if k != 'maxdepth'}
    out['rho'] = T0 / u - out['union']
    out['depth4_points'] = acc['maxdepth']
    out['C2sq_identity'] = out['C2'] + 6 * out['C3']
    return out, T0, K0

t0 = time.time()
A, T0a, K0a = moments(1e-6, nb=2_000_000)
A['gamma'] = 1e-6; A['T0_over_u'] = T0a / 1e-2; A['K0_u'] = K0a * 1e-2
res['momentsA_1e-6'] = A
print('moments 1e-6:', json.dumps(A), '%.0fs' % (time.time() - t0))
Ab, _, _ = moments(1e-3, nb=400_000, seed=7); Ab['gamma'] = 1e-3
res['momentsA_1e-3'] = Ab
print('moments 1e-3:', json.dumps(Ab))

# constants for the lemma: ||C2||_2^2 = (C2 + 6 C3) gamma^(1/3) = ... rho ; L^1 constants
cprime = 0.6925430942
C2, C3 = 0.019750, 0.000293
res['constants'] = {}
for name, l2 in [('exact C2^2 = C2 + 6 C3', C2 + 6 * C3), ('brief: 3 C2', 3 * C2), ('h164: 2 * 3 C2', 6 * C2)]:
    # L1 <= sqrt(|B| ||P||_2^2), |B| = 80 K0 / (eps rho)^2, K0 = 0.7927/rho, gamma^(1/3) = rho / c'
    val = np.sqrt(80 * (1.5 ** (1 / 3) * cprime) * l2 / cprime)  # = (eps rho) * L1 / 1 ... times 1/(eps rho)
    # L1 <= val/(eps rho) = val * K0/(0.7927 eps)
    res['constants'][name] = dict(l2_units_gamma13=l2, l2_units_rho=l2 / cprime, L1_const_times_K0_over_eps=float(val / (1.5 ** (1 / 3) * cprime)))
val3 = np.sqrt(168 * (1.5 ** (1 / 3) * cprime) * C3 / cprime)
res['constants']['triples (7 forms, |B| = 168 K0/delta^2, C3^2 = C3)'] = dict(L1_const_times_K0_over_eps=float(val3 / (1.5 ** (1 / 3) * cprime)))
print('constants', json.dumps(res['constants'], indent=1))

# ---------- Part B: smoothed pair total on a grid ----------
def smoothed(gamma, eps, nt=512, nb=8192):
    u = gamma ** (1 / 3)
    T0 = (1.5) ** (2 / 3) * u
    K0 = (1.5) ** (1 / 3) / u
    rho = cprime * u
    delta = eps * rho
    N = 1.0 / delta
    kmax = int(np.floor(K0 - 1e-12))
    t = (np.arange(nt) + 0.5) / nt
    beta = (np.arange(nb) + 0.5) / nb
    # pieces: primitive (k,j), (k',j') with k j' - k' j = +-1, k,k' <= kmax, k + k' > 1/T0 (Lemma F3),
    # fractions in [-0.5, 1.5] to cover the beta'-periodisation near 0 and 1
    pieces = []
    for k in range(1, kmax + 1):
        for kk in range(1, kmax + 1):
            if kk == k or (k + kk) * (T0 - gamma * k * kk) <= 1: continue
            if gcd(k, kk) != 1: continue
            for j in range(-k, 2 * k + 1):
                if gcd(abs(j), k) != 1: continue
                for jj in range(-kk, 2 * kk + 1):
                    if abs(k * jj - kk * j) != 1 or gcd(abs(jj), kk) != 1: continue
                    if (k, j) < (kk, jj):      # unordered pairs
                        if -0.5 <= j / k <= 1.5 and -0.5 <= jj / kk <= 1.5:
                            pieces.append((k, j, kk, jj))
    T = t[:, None]
    Ptil = np.zeros((nt, nb)); Dtot = np.zeros((nt, nb)); C2 = np.zeros((nt, nb)); mtil = np.zeros((nt, nb))
    for (k, j, kk, jj) in pieces:
        U = (k * beta - j)[None, :]; UU = (kk * beta - jj)[None, :]
        # five forms with their intervals: t in [0, T0]; U - t in [-2T0, -k^2 g]; U + t in [k^2 g, 2T0]; same for UU
        forms = [(T + 0 * U, 0.0, T0), (U - T, -2 * T0, -k * k * gamma), (U + T, k * k * gamma, 2 * T0),
                 (UU - T, -2 * T0, -kk * kk * gamma), (UU + T, kk * kk * gamma, 2 * T0)]
        Vp = [Vplus(w, a, b, N) for (w, a, b) in forms]
        Vm = [Vminus(w, a, b, N) for (w, a, b) in forms]
        ind = np.ones((nt, nb))
        for (w, a, b) in forms: ind *= ((w >= a) & (w <= b))
        M = np.ones((nt, nb))
        for v in Vp: M *= v
        err = np.zeros((nt, nb))
        for i in range(5):
            term = Vp[i] - Vm[i]
            for l in range(5):
                if l != i: term = term * Vp[l]
            err += term
        Ptil += M; Dtot += err; C2 += ind; mtil += M - err
    # independent C2 from the three smallest primitive values
    ks = np.arange(1, kmax + 1)
    kb = np.outer(beta, ks); jr = np.rint(kb)
    prim = np.gcd(jr.astype(np.int64), ks[None, :]) == 1
    m = np.where(prim, ks[None, :] ** 2 * gamma + np.abs(kb - jr), np.inf); m.sort(axis=1)
    Ngrid = ((T > m[None, :, 0]) & (T <= T0)).astype(int) + (T > m[None, :, 1]) + (T > m[None, :, 2])
    Ngrid = np.where(T <= T0, Ngrid, 0)
    C2ind = Ngrid * (Ngrid - 1) // 2
    out = dict(gamma=gamma, eps=eps, nt=nt, nb=nb, T0=T0, K0=K0, rho=rho, delta=delta, N=N, pieces=len(pieces),
               max_abs_C2_minus_independent=float(np.abs(C2 - C2ind).max()),
               min_Ptil_minus_C2=float((Ptil - C2).min()), min_C2_minus_mtil=float((C2 - mtil).min()),
               int_C2_over_u=float(C2.mean() / u), int_C2sq_over_u=float((C2 ** 2).mean() / u),
               int_Ptil_over_u=float(Ptil.mean() / u), int_Ptil_sq_over_u=float((Ptil ** 2).mean() / u),
               smoothing_error_L1_over_eps_rho=float((Ptil - C2).mean() / (eps * rho)),
               Dtot_L1_over_eps_rho=float(Dtot.mean() / (eps * rho)), sup_Dtot=float(Dtot.max()),
               sup_Ptil=float(Ptil.max()), sup_Ptil_minus_C2=float((Ptil - C2).max()))
    # FFT: coefficients of the grid function (trig polynomial if the grid resolves the box)
    F = np.fft.fft2(Ptil) / (nt * nb)
    r = np.fft.fftfreq(nt) * nt; R = np.fft.fftfreq(nb) * nb
    inbox = (np.abs(r)[:, None] <= 5 * N) & (np.abs(R)[None, :] <= 4 * N * K0)
    absF = np.abs(F)
    out['L1_coeff_total'] = float(absF.sum()); out['L1_coeff_inbox'] = float(absF[inbox].sum())
    out['energy_outside_box_fraction'] = float((absF[~inbox] ** 2).sum() / (absF ** 2).sum())
    out['box_size_formula_80NNK0'] = 80 * N * N * K0; out['box_size_grid'] = int(inbox.sum())
    out['cs_bound_sqrt_B_L2'] = float(np.sqrt(80 * N * N * K0 * (Ptil ** 2).mean()))
    out['L1_in_units_K0_over_eps'] = out['L1_coeff_total'] / (K0 / eps)
    out['cs_bound_in_units_K0_over_eps'] = out['cs_bound_sqrt_B_L2'] / (K0 / eps)
    out['lemma_const_from_C2_only'] = float(np.sqrt(80 * N * N * K0 * (C2 ** 2).mean()) / (K0 / eps))
    out['max_r_with_coeff_gt_1e-9'] = float(np.abs(r)[(absF > 1e-9).any(axis=1)].max())
    out['max_R_with_coeff_gt_1e-9'] = float(np.abs(R)[(absF > 1e-9).any(axis=0)].max())
    return out

for eps in (0.6, 0.3):
    t0 = time.time()
    Bres = smoothed(1e-3, eps)
    Bres['seconds'] = time.time() - t0
    res['smoothed_eps_%g' % eps] = Bres
    print('smoothed eps', eps, json.dumps(Bres, indent=1))

json.dump(res, open(OUT, 'w'), indent=1)
print('written', OUT)
