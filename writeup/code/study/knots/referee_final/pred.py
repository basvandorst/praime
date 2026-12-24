#!/usr/bin/env python3
"""Referee prediction for the untouched cell [1600000, 1800000), own implementation of 10a-10j.
No Legendre symbol of any prime of the cell is computed here. Uses: prime positions (sieve) for P and
the window, HL constants, PNT in progressions, Jacobi symbols of small integers (arc weights), squares.
Outputs: pred.json and prints the registered values."""
import sys, json, math
import numpy as np
from math import gcd, log
import gmpy2

X1, X2 = 1600000, 1800000
XC = 1700000.0
RLO, RHI = 0.95, 1.05
VMAX, TMAX = 12, 200
NK_R = int(sys.argv[1]) if len(sys.argv) > 1 else 300  # moduli per class for the R block
SEED = 20261225

def sieve(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i*i::i] = False
    return s

isp = sieve(X2 + 10)
primes_cell = np.nonzero(isp[X1:X2])[0] + X1
primes_cell = primes_cell[primes_cell % 4 == 1]
P = len(primes_cell)

# moduli: odd squarefree k in the band
kmin, kmax = int(RLO * XC), int(RHI * XC)
spf = np.zeros(kmax + 1, dtype=np.int32)
for q in range(2, int(kmax ** 0.5) + 1):
    if spf[q] == 0:
        spf[q*q::q][spf[q*q::q] == 0] = q
sqf = np.ones(kmax + 1, dtype=bool)
for q in range(2, int(kmax ** 0.5) + 1):
    if spf[q] == 0 or q < 2:
        pass
    if isp[q]:
        sqf[q*q::q*q] = False
ks = np.arange(kmin | 1, kmax + 1, 2)
ks = ks[sqf[ks]]
k1 = ks[ks % 4 == 1]; k3 = ks[ks % 4 == 3]
rng = np.random.default_rng(SEED)

out = {'cell': [X1, X2], 'xc': XC, 'P': int(P), 'nk1': len(k1), 'nk3': len(k3)}
print('P =', P, 'moduli class1', len(k1), 'class3', len(k3))

# ---------------- window density and transform ----------------
NPIECE = 256
edges = np.linspace(X1, X2, NPIECE + 1)
mid = 0.5 * (edges[:-1] + edges[1:])
dens = 1.0 / np.log(mid)                      # primes = 1 mod 4 have density 1/(2 ln x); the normalisation cancels
dens_norm = dens / np.sum(dens * np.diff(edges))

def What(theta):
    """normalised window transform (1/P) sum_p e(p theta) under PNT: int e(x theta) rho(x) dx."""
    theta = np.asarray(theta, dtype=float)
    th = np.where(theta == 0, 1e-300, theta)
    a = edges[:-1][:, None]; b = edges[1:][:, None]
    piece = (np.exp(2j*np.pi*b*th[None, :]) - np.exp(2j*np.pi*a*th[None, :])) / (2j*np.pi*th[None, :])
    res = np.sum(dens_norm[:, None] * piece, axis=0)
    return np.where(theta == 0, 1.0 + 0j, res)

# ---------------- 1. Goldbach term (10d) ----------------
C2 = 0.6601618158468696
def S_sing(k):
    """HL singular series for n = 2k (k odd): 2 C2 prod_{q | k} (q-1)/(q-2)."""
    s = 2 * C2; kk = int(k)
    while kk > 1:
        q = int(spf[kk]) if spf[kk] else kk
        s *= (q - 1) / (q - 2);
        while kk % q == 0: kk //= q
    return s

def goldbach_pred(karr, nsamp=4000):
    """E_k[C_k]/P data-free: C_k = S(2k) * int_{overlap} dx/(2 ln x) / ln(2k - x)."""
    sel = rng.choice(karr, size=min(nsamp, len(karr)), replace=False)
    vals = []
    xs = np.linspace(X1, X2, 20001); dx = xs[1] - xs[0]
    for k in sel:
        lo, hi = max(X1, 2*k - X2), min(X2, 2*k - X1)
        if hi <= lo: vals.append(0.0); continue
        m = (xs >= lo) & (xs < hi)
        x = xs[m]
        integ = np.sum(1.0/(2*np.log(x)) / np.log(2*k - x)) * dx
        vals.append(S_sing(k) * integ)
    return float(np.mean(vals) / P), float(np.std(vals) / P / np.sqrt(len(vals)))

G3c, G3e = goldbach_pred(k3)
G1c, G1e = goldbach_pred(k1)
diag1 = 2 * P / XC
out['EC_over_P_class1'] = G1c; out['EC_over_P_class3'] = G3c; out['two_P_over_k'] = diag1
out['G1'] = G1c - diag1; out['G3'] = -G3c
print('Goldbach E[C]/P: class1 %.4f class3 %.4f ; 2P/k %.4f ; G1 = %.4f, G3 = %.4f' % (G1c, G3c, diag1, G1c - diag1, -G3c))

# ---------------- 2. Square-shift term Q (10a), class 1 ----------------
def Q_pred(karr, nk=40, QMAX=3000):
    sel = np.sort(rng.choice(karr, size=nk, replace=False))
    qs = [q for q in range(3, QMAX) if isp[q]]
    res_short, res_full, EN_pnt, EN_loc = [], [], [], []
    for k in sel:
        k = int(k)
        terms = []  # (eps, m, 2/ln)
        mmax = int(math.isqrt(max(k - X1, X2 - k))) + 1
        for m in range(2, mmax + 1, 2):
            for eps in (1, -1):
                n = k + eps * m * m
                if X1 <= n < X2:
                    terms.append((eps, m, 2.0 / log(n)))
        eps = np.array([t[0] for t in terms]); mm = np.array([t[1] for t in terms]); w = np.array([t[2] for t in terms])
        EN = w.sum()
        # symmetric shortcut
        F = 1.0
        for q in qs:
            if q % 4 == 1: F *= 1 + 1.0 / (q - 1) ** 2
        res_short.append(EN * EN * F / P)
        # full local model: pair factor prod_q Pr_k[q !| k+eps m^2 and q !| k+eps' m'^2] / (1-1/q)^2 ; single factor likewise
        single = np.ones(len(terms)); pair = np.ones((len(terms), len(terms)))
        for q in qs:
            w0 = 1.0 / (q + 1); wn = q / ((q + 1.0) * (q - 1))
            a = (-eps * (mm * mm % q)) % q
            wa = np.where(a == 0, w0, wn)
            single *= (1 - wa) / (1 - 1.0 / q)
            same = (a[:, None] == a[None, :])
            pr = 1 - wa[:, None] - wa[None, :] + np.where(same, wa[:, None], 0.0)
            pair *= pr / (1 - 1.0 / q) ** 2
        W = w * single
        EN_loc.append(W.sum()); EN_pnt.append(EN)
        M = (w[:, None] * w[None, :]) * pair
        np.fill_diagonal(M, 0.0)
        res_full.append(M.sum() / P)
    return float(np.mean(res_short)), float(np.mean(res_full)), float(np.mean(EN_pnt)), float(np.mean(EN_loc))

Qs, Qf, ENp, ENl = Q_pred(k1)
out['Q_shortcut'] = Qs; out['Q_full_local'] = Qf; out['EN1_pnt'] = ENp; out['EN1_local'] = ENl
print('Q: shortcut %.4f, full local %.4f ; E N1: PNT %.2f, local %.2f' % (Qs, Qf, ENp, ENl))

# ---------------- 3. R block (10h/10j): Farey major arcs, derived weights, PNT amplitudes ----------------
small_primes = [q for q in range(2, 201) if isp[q]]
def expvec(n):
    e = np.zeros(len(small_primes), dtype=np.int16); n = abs(int(n))
    for i, q in enumerate(small_primes):
        while n % q == 0: e[i] += 1; n //= q
    return e
tvecs = {t: expvec(t) for t in range(1, TMAX + 1)}
vvecs = {v: expvec(v) for v in range(1, VMAX + 1)}
pi13 = [i for i, q in enumerate(small_primes) if q >= 13]
idx = {q: i for i, q in enumerate(small_primes)}
def kernel13(t):
    e = tvecs[abs(t)]; kk = 1
    for i in pi13:
        if e[i] % 2: kk *= small_primes[i]
    return kk

def allowed_res(v):
    if v == 1: return [0]
    a = [x for x in range(v) if gcd(x, v) == 1]
    if v % 4 == 0: a = [x for x in a if x % 4 == 1]
    return a
def c4(u, v):
    a = np.array(allowed_res(v)); return np.mean(np.exp(2j*np.pi*a*u/v))
arcs = [(0, 1)] + [(u, v) for v in range(2, VMAX + 1) for u in range(1, v) if gcd(u, v) == 1 and 2*u <= v]
c4tab = {uv: c4(*uv) for uv in arcs}

def der_block(k, cls):
    k = int(k)
    pts = []  # (u, v, t, m)
    for (u, v) in arcs:
        if v == 1:
            for t in range(1, TMAX + 1): pts.append((0, 1, t, t))
            continue
        r = (-u * k) % v
        t0 = -TMAX + ((r - (-TMAX)) % v)
        for t in range(t0, TMAX + 1, v):
            if t == 0: continue  # m = uk/v shares a factor with k: chi_k(m) = 0
            m = (u * k + t) // v
            if 1 <= m <= (k - 1) // 2: pts.append((u, v, t, m))
    N = len(pts)
    U = np.array([p[0] for p in pts]); V = np.array([p[1] for p in pts]); T = np.array([p[2] for p in pts]); M = np.array([p[3] for p in pts], dtype=np.int64)
    # amplitudes
    th = T / (V * k)
    W = P * np.array([c4tab[(u, v)] for u, v in zip(U, V)]) * What(th)
    X = W.real if cls == 1 else W.imag
    # exponent matrix of t v
    E = np.array([tvecs[abs(t)] + vvecs[v] for t, v in zip(T, V)], dtype=np.int16)  # N x 46
    kern = np.array([kernel13(t) for t in T])
    kdiv = [q for q in small_primes if k % q == 0]            # primes <= 200 dividing k
    kdiv_small = [q for q in (3, 5, 7, 11) if k % q == 0]
    # start with weight 1 for all pairs
    w = np.ones((N, N))
    # free large primes: kernels equal
    w *= (kern[:, None] == kern[None, :])
    # large primes dividing k: zero if they divide t_i t_j
    for q in kdiv:
        if q >= 13:
            d = (T % q == 0)
            w *= ~(d[:, None] | d[None, :])
    # 2-part parity
    e2 = E[:, idx[2]]
    w *= (((e2[:, None] + e2[None, :]) % 2) == 0)
    # sign
    kp_sign_base = None
    neg = (np.sign(T)[:, None] * np.sign(T)[None, :]) < 0
    # primes 3,5,7,11
    for q in (3, 5, 7, 11):
        eq = E[:, idx[q]]; esum = eq[:, None] + eq[None, :]
        qv = (V % q == 0); inv = qv[:, None] | qv[None, :]     # q | v_i v_j
        if k % q == 0:
            # q | k: if q | v_i v_j -> chi_q(m_i m_j) * Jacobi(q, k')^esum (k' = k/g, computed below per pair via g); else [q !| n]
            a = np.array([int(gmpy2.jacobi(int(m), q)) for m in M])
            w = np.where(inv, w * (a[:, None] * a[None, :]), w * (esum == 0))
        else:
            # q !| k: pinned if q | v_i v_j: Jacobi(q, k')^esum ; else parity
            w = np.where(inv, w, w * ((esum % 2) == 0))
    # pinned factors Jacobi(q, k') for q in {3,5,7,11} with q | v_i v_j, where k' = k / g, g = prod{q in kdiv_small : q | v_i v_j}
    # compute g per pair
    gmat = np.ones((N, N), dtype=np.int64)
    for q in kdiv_small:
        qv = (V % q == 0); inv = qv[:, None] | qv[None, :]
        gmat = np.where(inv, gmat * q, gmat)
    gvals = np.unique(gmat)
    for g in gvals:
        kp = k // int(g)
        sel = (gmat == g)
        fac = np.ones((N, N))
        for q in (3, 5, 7, 11):
            eq = E[:, idx[q]]; esum = eq[:, None] + eq[None, :]
            qv = (V % q == 0); inv = qv[:, None] | qv[None, :]
            j = int(gmpy2.jacobi(q, kp))
            fac = np.where(inv, fac * np.where(esum % 2 == 1, j, 1.0), fac)
        sgn = -1.0 if (kp % 4 == 3) else 1.0
        fac = np.where(neg, fac * sgn, fac)
        w = np.where(sel, w * fac, w)
    np.fill_diagonal(w, 0.0)
    val = 4.0 / (k * P) * (X @ w @ X)
    return val, N

def R_pred(karr, cls, nk):
    sel = rng.choice(karr, size=nk, replace=False)
    vals = []
    for i, k in enumerate(sel):
        v, N = der_block(k, cls); vals.append(v)
        if i % 50 == 0: print('  R block class %d: %d/%d, running mean %.4f (N=%d)' % (cls, i, nk, np.mean(vals), N), flush=True)
    vals = np.array(vals)
    return float(vals.mean()), float(vals.std() / np.sqrt(len(vals)))

R1, R1e = R_pred(k1, 1, NK_R)
R3, R3e = R_pred(k3, 3, NK_R)
out['R1_DERPNT'] = R1; out['R1_se'] = R1e; out['R3_DERPNT'] = R3; out['R3_se'] = R3e
print('R block (DER^PNT): class1 %.4f +- %.4f ; class3 %.4f +- %.4f' % (R1, R1e, R3, R3e))

V1 = out['G1'] + Qf + R1; V3 = out['G3']
out['V1_pred'] = V1; out['V3_pred'] = V3
print('V1 pred = G1 + Q + R = %.4f + %.4f + %.4f = %.4f ; V3 pred = %.4f' % (out['G1'], Qf, R1, V1, V3))

# ---------------- 4. Delta_7 and Delta_ro (10g) ----------------
js = np.arange(X1 + ((1 - X1) % 4), X2, 4)
J7 = int(np.sum((js % 3 != 0) & (js % 5 != 0) & (js % 7 != 0)))
delta7 = P / J7
squares = []
for s in range(int(math.isqrt(X1)) + 1, int(math.isqrt(X2)) + 1):
    if s % 2 == 0 or s*s < X1 or s*s >= X2: continue
    if s % 3 == 0 or s % 5 == 0 or s % 7 == 0: continue
    c = 1.0; ss = s
    while ss > 1:
        l = int(spf[ss]) if spf[ss] else ss
        c *= l / (l + 1.0)
        while ss % l == 0: ss //= l
    squares.append((s, c))
# 7-smooth core of |s^2 - k|: fraction of class-1 k for which the core is NOT 7-smooth
def core_is_7smooth(n):
    n = abs(int(n))
    if n == 0: return True
    for q in (2, 3, 5, 7):
        while n % q == 0: n //= q
    # remaining part must be a perfect square
    r = math.isqrt(n); return r * r == n
selk = rng.choice(k1, size=400, replace=False)
rough_frac = []
for s, c in squares:
    fr = np.mean([0.0 if core_is_7smooth(s*s - k) else 1.0 for k in selk]); rough_frac.append(fr)
D7 = -delta7 * sum(c for s, c in squares)
Dro = -delta7 * sum(c * f for (s, c), f in zip(squares, rough_frac))
out['J7'] = J7; out['delta7'] = delta7; out['n_squares'] = len(squares); out['Delta7_pred'] = D7; out['Delta_ro_pred'] = Dro
print('Delta_7 pred %.3f (J7 %d, delta %.4f, %d squares), Delta_ro pred %.3f' % (D7, J7, delta7, len(squares), Dro))

json.dump(out, open('pred.json', 'w'), indent=1)
