"""Round 213: the smooth background 1/n + 1/m of the covariance kernel of Lambda(n) - 1.
Registration: writeup/data/study/preregister/round213.txt (rules R1-R7).  Note: variance/BACKGROUND_22DEC.md.
Usage: r213.py            (all rules; primes to 1e8 by a segmented sieve; < 400 MB, about a minute)
Results: writeup/data/study/r213.json."""
import json, math, os
import numpy as np

EG = 0.5772156649015329
G1S = -0.0728158454836767            # first Stieltjes constant
L2PI = math.log(2 * math.pi)
C1 = 2 + EG - math.log(4 * math.pi)
A0, B0 = -L2PI, 1 + EG
I0 = 3 + EG + EG ** 2 + 2 * G1S - math.log(4 * math.pi) - math.pi ** 2 / 8
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'study', 'r213.json')

def primes_to(n, seg=10 ** 7):
    r = int(n ** 0.5) + 1
    s = np.ones(r + 1, dtype=bool); s[:2] = False
    for i in range(2, int(r ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    base = np.nonzero(s)[0]
    out = [base[base <= n]]
    lo = r + 1
    while lo <= n:
        hi = min(lo + seg, n + 1)
        t = np.ones(hi - lo, dtype=bool)
        for p in base:
            p = int(p)
            if p * p >= hi: break
            st = max(p * p, ((lo + p - 1) // p) * p)
            t[st - lo::p] = False
        out.append(np.nonzero(t)[0] + lo)
        lo = hi
    return np.concatenate(out).astype(np.int64)

def mangoldt_table(pr, n):
    """sorted prime powers <= n with Lambda."""
    ks, ls = [pr], [np.log(pr.astype(np.float64))]
    a = 2
    while 2 ** a <= n:
        q = pr[pr <= int(round(n ** (1.0 / a))) + 1]
        pw = q ** a
        m = pw <= n
        ks.append(pw[m]); ls.append(np.log(q[m].astype(np.float64)))
        a += 1
    k = np.concatenate(ks); l = np.concatenate(ls)
    o = np.argsort(k, kind='stable')
    return k[o], l[o]

def T(y):
    y = np.asarray(y, dtype=np.float64)
    out = np.empty_like(y)
    one = y == 1.0
    big = y > 50
    mid = ~one & ~big
    out[one] = 1 - math.log(2)
    ym = y[mid]
    out[mid] = -0.5 * np.log1p(-ym ** -2.0) - ym * np.arctanh(1 / ym) + 1
    yb = y[big]
    out[big] = sum(yb ** (-2.0 * j) / (2 * j * (2 * j + 1)) for j in range(1, 8))
    return out

class Lines:
    """L(y) = sum_{k<=y} w_k (y/k - 1) and its integral against du/u, from cumulative sums."""
    def __init__(self, k, w):
        self.k = k
        kf = k.astype(np.longdouble); wl = w.astype(np.longdouble)
        z = np.zeros(1, dtype=np.longdouble)
        self.s1 = np.concatenate([z, np.cumsum(wl / kf)])
        self.s0 = np.concatenate([z, np.cumsum(wl)])
        self.sl = np.concatenate([z, np.cumsum(wl * np.log(kf))])
    def L(self, y):
        y = np.asarray(y, dtype=np.float64)
        i = np.searchsorted(self.k, y, side='right')
        return (y.astype(np.longdouble) * self.s1[i] - self.s0[i]).astype(np.float64)
    def psi(self, y):
        i = np.searchsorted(self.k, np.asarray(y, dtype=np.float64), side='right')
        return self.s0[i].astype(np.float64)
    def intL(self, W):
        """int_1^W L(u) du/u = sum_{k<=W} w_k [(W-k)/k - ln(W/k)]."""
        W = np.asarray(W, dtype=np.float64)
        i = np.searchsorted(self.k, W, side='right')
        Wl = W.astype(np.longdouble)
        return (Wl * self.s1[i] - self.s0[i] - np.log(Wl) * self.s0[i] + self.sl[i]).astype(np.float64)

def P_of(lines, y):
    y = np.asarray(y, dtype=np.float64)
    return lines.L(y) - y * np.log(y) + T(y)

def g_of(lines, y, A=A0, B=B0):
    y = np.asarray(y, dtype=np.float64)
    return P_of(lines, y) + A + B * y

def intT(W):
    """int_1^W T(u) du/u = sum_j (1 - W^-2j)/(4 j^2 (2j+1))."""
    W = np.asarray(W, dtype=np.float64)
    tot = math.pi ** 2 / 24 - 1 + math.log(2)
    j = np.arange(1, 400, dtype=np.float64)[:, None]
    return tot - np.sum(W[None, :] ** (-2 * j) / (4 * j * j * (2 * j + 1)), axis=0)

def intg(lines, W, A=A0, B=B0):
    """int_1^W g(u) du/u in closed form."""
    W = np.asarray(W, dtype=np.float64)
    return lines.intL(W) - (W * np.log(W) - W + 1) + A * np.log(W) + B * (W - 1) + intT(W)

def Z(lines, N, y, A=A0, B=B0, extra=None, extra_int=None, extra_I0=0.0):
    n = np.arange(1, N + 1, dtype=np.float64)
    gv = g_of(lines, n * y, A, B)
    gN = gv[-1]
    tot = float(np.sum(gv / n)) - gN / (2 * N) - float(intg(lines, np.array([N * y]), A, B)[0])
    i0 = I0 + (A - A0) * 1.0 + (B - B0) * 0.0   # int_0^1 u*(A') du/u = A' for a constant shift of A (q(u) = u a below 1)
    tot -= i0
    if extra is not None:
        ev = extra(n * y)
        tot += float(np.sum(ev / n)) - ev[-1] / (2 * N) - float(extra_int(N * y)) - extra_I0
    return tot

def lsfit(F, y):
    """least squares of (F + A + B y)/sqrt(y); returns A, B, max |resid|/sqrt y."""
    X = np.stack([1 / np.sqrt(y), np.sqrt(y)], axis=1)
    sol = np.linalg.lstsq(X, -F / np.sqrt(y), rcond=None)[0]
    res = (F + sol[0] + sol[1] * y) / np.sqrt(y)
    return float(sol[0]), float(sol[1]), float(np.max(np.abs(res)))

def main():
    R = {}
    pr = primes_to(10 ** 8)
    R['pi_1e8'] = int(len(pr))
    assert len(pr) == 5761455
    k7, l7 = mangoldt_table(pr[pr <= 10 ** 7], 10 ** 7)
    lines = Lines(k7, l7)

    # ---- code checks (before anything else) ----
    g1 = float(g_of(lines, np.array([1.0]))[0])
    D = lambda d: ((2 + d) * g1 - 2 * float(g_of(lines, np.array([1.0 + d]))[0])) / d
    R['check'] = {'g1': g1, 'c1': C1, 'D1': D(1.0), 'D1_exact': math.log(27 / (4 * math.pi)) - EG,
                  'D(1e-6)-ln(1e6)': D(1e-6) - math.log(1e6), 'sieve_const': 1 - EG - L2PI, 'I0': I0}
    assert abs(g1 - 0.046191) < 1e-6 and abs(D(1.0) - 0.187597) < 1e-6
    assert abs(D(1e-6) - math.log(1e6) - (1 - EG - L2PI)) < 1e-4

    # ---- R1 ----
    yG1 = 1e6 * 10 ** (np.arange(2001) / 2000.0)
    PG1 = P_of(lines, yG1)
    Bhat = -float(np.mean(PG1 / yG1))
    R['R1'] = {'Bhat': Bhat, 'target': B0, 'diff': Bhat - B0, 'tol': 5e-5, 'pass': abs(Bhat - B0) <= 5e-5}

    # ---- R2 ----
    yG2 = 10 * 10 ** (6 * np.arange(20001) / 20000.0)
    PG2 = P_of(lines, yG2)
    lo = np.max((-C1 * np.sqrt(yG2) - PG2 - A0) / yG2)
    hi = np.min((C1 * np.sqrt(yG2) - PG2 - A0) / yG2)
    gG2 = PG2 + A0 + B0 * yG2
    mx = float(np.max(np.abs(gG2) / np.sqrt(yG2)))
    R['R2'] = {'B_lo': float(lo), 'B_hi': float(hi), 'lo-B0': float(lo - B0), 'hi-B0': float(hi - B0),
               'width': float(hi - lo), 'max|g|/sqrt(y)': mx, 'c1': C1,
               'pass': bool(lo <= B0 <= hi and hi - lo <= 3.0e-5)}
    assert mx <= C1 + 1e-6, mx

    # ---- R3 (b) ----
    k8, l8 = mangoldt_table(pr, 10 ** 8)
    cs = np.concatenate([[0.0], np.cumsum(l8.astype(np.longdouble)).astype(np.float64)])
    nj = int(math.floor(math.log(1e4) / math.log1p(1e-4) + 1e-9))
    xj = 1e4 * (1 + 1e-4) ** np.arange(nj + 1)
    xj = xj[xj <= 1e8]
    psi = cs[np.searchsorted(k8, xj, side='right')]
    e2 = (psi - xj) ** 2 / xj
    c1hat = float(np.mean(e2))
    Ahat = c1hat - (1 - math.log(2)) - B0
    m2 = xj <= 2e7
    R['R3'] = {'points': int(len(xj)), 'c1hat': c1hat, 'Ahat': Ahat, 'target': A0, 'diff': Ahat - A0,
               'c1hat_x<=2e7': float(np.mean(e2[m2])), 'points_x<=2e7': int(m2.sum()),
               'A_from_Bhat': c1hat - (1 - math.log(2)) - Bhat, 'pass': abs(Ahat - A0) <= 2e-3}
    del k8, l8, cs, psi

    # ---- R4 ----
    V = math.log(1e7); dv = 1e-3
    v = np.arange(0, V + dv / 2, dv); v = v[v <= V]
    y = np.exp(v); y[0] = 1.0
    c = g_of(lines, y) * np.exp(-v / 2)
    w = np.exp(-v * v / 18)
    def S(f, t):
        z = f * w * np.cos(t * v)
        return 2 * dv * (np.sum(z) - 0.5 * (z[0] + z[-1]))
    hM = -(v + 2) * np.exp(-v / 2)
    ts = list(range(11))
    St = [float(S(c, t)) for t in ts]
    Sn = [float(S(c + hM, t)) for t in ts]
    Sb = [float(S(c - hM, t)) for t in ts]
    R['R4'] = {'points': int(len(v)), 't': ts, 'S_true': St, 'S_noM': Sn, 'S_b2': Sb,
               'unwindowed_FT_h_noM': [-1 / (0.25 + t * t) ** 2 for t in ts],
               'pass_a': max(abs(s) for s in St) <= 1e-4, 'pass_b': max(Sn) <= -5e-5}

    # ---- R5 ----
    r5 = {}
    a, b, M = lsfit(PG1, yG1); r5['0_truth'] = {'A': a, 'B': b, 'M': M, 'pass': M <= 0.1}
    del pr
    lg = np.log(np.arange(1, 10 ** 7 + 1, dtype=np.float64))          # ln 1 = 0: k = 1 has weight 0
    s0 = np.cumsum(lg); lg /= np.arange(1, 10 ** 7 + 1, dtype=np.float64); s1 = np.cumsum(lg)
    iy = np.floor(yG1).astype(np.int64) - 1
    F = yG1 * s1[iy] - s0[iy] - yG1 * np.log(yG1) + T(yG1)
    a, b, M = lsfit(F, yG1); r5['i_lnk'] = {'A': a, 'B': b, 'M': M, 'pass': M >= 100}
    del lg, s0, s1
    F = PG1 + yG1 * np.log(yG1)
    a, b, M = lsfit(F, yG1); r5['ii_no_1/n'] = {'A': a, 'B': b, 'M': M, 'pass': M >= 100}
    F = PG1 + math.log(6) * (yG1 / 6 - 1)
    a, b, M = lsfit(F, yG1)
    Bh6 = -float(np.mean(F / yG1))
    r5['iii_corner6'] = {'A': a, 'B': b, 'M': M, 'Bhat_R1': Bh6, 'pred': B0 - math.log(6) / 6,
                         'diff': Bh6 - (B0 - math.log(6) / 6),
                         'pass': M <= 0.1 and abs(Bh6 - (B0 - math.log(6) / 6)) <= 5e-5}
    R['R5'] = r5

    # ---- R6 ----
    r6 = {}
    qM = lambda u: -np.log(u) - 2
    qMint = lambda W: -math.log(W) ** 2 / 2 - 2 * math.log(W)     # int_1^W q du/u
    qMI0 = -3.0                                                    # int_0^1 u (ln u - 2) du/u
    ok_a = True; ok_b = True
    for yy in (1.0, 1.5, 2.0, 3.7):
        row = {}
        for N in (10 ** 3, 10 ** 4, 10 ** 5):
            row['Z_%d' % N] = Z(lines, N, yy)
        N = 10 ** 5
        zt = row['Z_%d' % N]
        za = Z(lines, N, yy, A=A0 + 0.1)
        zm = Z(lines, N, yy, extra=qM, extra_int=qMint, extra_I0=qMI0)
        pa = 0.1 * (EG - 1 - math.log(yy))
        pm = 3 - 2 * EG - G1S - EG * math.log(yy) + 2 * math.log(yy) + 0.5 * math.log(yy) ** 2
        row.update({'bound': 0.02 * math.sqrt(yy), 'ctrlA': za - zt, 'ctrlA_pred': pa,
                    'ctrl_noM': zm - zt, 'ctrl_noM_pred': pm})
        ok_a &= abs(zt) <= 0.02 * math.sqrt(yy)
        ok_b &= abs(za - zt - pa) <= 1e-3 and abs(zm - zt - pm) <= 1e-3
        r6['y=%g' % yy] = row
    r6['pass_a'] = bool(ok_a); r6['pass_b'] = bool(ok_b)
    R['R6'] = r6

    # ---- R7 ----
    def Sz(k, z, J=None):
        ps = [p for p in (2, 3, 5, 7, 11, 13) if p <= z]
        Pz = int(np.prod(ps))
        j = np.arange(Pz if J is None else J + 1)
        s = np.ones(len(j))
        for p in ps:
            n = np.arange(p)
            nu = np.array([np.count_nonzero((n * (k * n + r)) % p == 0) for r in range(p)])
            s *= (1 - nu[j % p] / p) / (1 - 1 / p) ** 2
        return s
    r7 = {}; mxdev = 0.0
    for z in (5, 7, 11, 13):
        for k in (2, 3, 4, 5, 6, 7, 9, 10):
            d = float(np.sum(Sz(k, z) - 1)); mxdev = max(mxdev, abs(d))
    r7['max|period sum|'] = mxdev; r7['pass'] = mxdev <= 1e-9
    def lamz(k, z):
        for p in (2, 3, 5, 7, 11, 13):
            if k % p == 0:
                while k % p == 0: k //= p
                return math.log(p) if (k == 1 and p <= z) else 0.0
        return 0.0
    ces = {}
    for k in (2, 3, 4, 5, 6, 7, 9, 10):
        row = {}
        for J in (100, 1000):
            s = Sz(k, 13, J); jj = np.arange(J + 1)
            row['J=%d' % J] = float(np.sum((1 - jj[1:] / J) * s[1:]) - J / 2)
        row['-Lambda_z/2'] = -lamz(k, 13) / 2
        ces['k=%d' % k] = row
    r7['cesaro_z13'] = ces
    R['R7'] = r7

    with open(OUT, 'w') as f: json.dump(R, f, indent=1)
    print(json.dumps(R, indent=1))

if __name__ == '__main__':
    main()
