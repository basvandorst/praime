"""Round 215: RH as positivity of the prime covariance c(y) = g(y)/sqrt(y); finite matrices as a pinning device.
Registration: writeup/data/study/preregister/round215.txt.  Note: variance/POSITIVE_TYPE_22DEC.md.
Usage: r215.py base     sieve to 1e8: code checks, sup table, c on the four grids, unperturbed spectra
                        -> writeup/data/study/r215_base.json   (before the registration; about 1 min, < 500 MB)
       r215.py rules    registered rules R1-R9 (needs r215_base.json) -> writeup/data/study/r215.json
"""
import json, math, os, sys
import numpy as np
import scipy.linalg as sl

EG = 0.5772156649015329
G1S = -0.0728158454836767            # first Stieltjes constant
L2PI = math.log(2 * math.pi)
C1 = 2 + EG - math.log(4 * math.pi)  # c(1) = sum over zeros of 1/(rho(1-rho))
A0, B0 = -L2PI, 1 + EG
I0 = 3 + EG + EG ** 2 + 2 * G1S - math.log(4 * math.pi) - math.pi ** 2 / 8
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, '..', '..', 'data', 'study')
ZEROS = os.path.join(HERE, '..', '..', 'data', 'riemann', 'zeros_40000_flint.txt')
YMAX = 10 ** 8
HS = {'0.05': 0.05, '0.1': 0.1, '0.2': 0.2, 'ln2/4': math.log(2) / 4}
LD = np.longdouble

def nmax(h):
    return int(math.floor(math.log(YMAX) / h + 1e-12)) + 1     # v_i = i h, i < N, e^{v} <= 1e8

def base_primes(r):
    s = np.ones(r + 1, dtype=bool); s[:2] = False
    for i in range(2, int(r ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0].astype(np.int64)

def segments(n, seg=10 ** 7):
    """yields sorted arrays (k, Lambda(k)) of the prime powers in consecutive blocks up to n."""
    r = int(n ** 0.5) + 1
    base = base_primes(r)
    pk, pl = [], []
    for p in base:
        p = int(p); q = p * p
        while q <= n:
            pk.append(q); pl.append(math.log(p)); q *= p
    pk = np.array(pk, dtype=np.int64); pl = np.array(pl)
    lo = 2
    while lo <= n:
        hi = min(lo + seg, n + 1)
        t = np.ones(hi - lo, dtype=bool)
        for p in base:
            p = int(p)
            if p * p >= hi: break
            st = max(p * p, ((lo + p - 1) // p) * p)
            t[st - lo::p] = False
        k = np.nonzero(t)[0] + lo
        l = np.log(k.astype(np.float64))
        m = (pk >= lo) & (pk < hi)
        k = np.concatenate([k, pk[m]]); l = np.concatenate([l, pl[m]])
        o = np.argsort(k, kind='stable')
        yield k[o], l[o]
        lo = hi

def T(y):
    """sum_{j>=1} y^(-2j)/(2j(2j+1)) = 1 - (1/2) ln(1 - y^-2) - y artanh(1/y); T(1) = 1 - ln 2."""
    y = np.atleast_1d(np.asarray(y, dtype=np.float64))
    out = np.empty_like(y)
    one = y <= 1.0 + 1e-15
    big = y > 30
    mid = ~one & ~big
    out[one] = 1 - math.log(2)
    ym = y[mid]
    out[mid] = -0.5 * np.log1p(-ym ** -2.0) - ym * np.arctanh(1 / ym) + 1
    yb = y[big]
    out[big] = sum(yb ** (-2.0 * j) / (2 * j * (2 * j + 1)) for j in range(1, 7))
    return out

def small_table(n=10 ** 5):
    ks, ls = [], []
    for k, l in segments(n): ks.append(k); ls.append(l)
    return np.concatenate(ks), np.concatenate(ls)

def g_small(y, tab=None, A=A0, B=B0, tau=1.0, lam_scale=None):
    """g(y) for an array y in [1, 1e5], direct sum (float64).  lam_scale: dict prime -> factor on ln p."""
    if tab is None: tab = small_table()
    k, l = tab
    y = np.atleast_1d(np.asarray(y, dtype=np.float64))
    if lam_scale:
        l = l.copy()
        for p, f in lam_scale.items():
            q = p
            while q <= k[-1]:
                l[np.searchsorted(k, q)] *= f; q *= p
    c1 = np.concatenate([[0.0], np.cumsum(l / k)]); c0 = np.concatenate([[0.0], np.cumsum(l)])
    i = np.searchsorted(k, y, side='right')
    return c1[i] * y - c0[i] - y * np.log(y) + B * y + A + tau * T(y)

def zero_c(v, gam):
    """c(e^v) from the zeros on the line: 2 sum_{gamma>0} cos(gamma v)/(1/4 + gamma^2)."""
    w = 2.0 / (0.25 + gam ** 2)
    return np.array([float(np.sum(w * np.cos(gam * x))) for x in np.atleast_1d(v)])

def toeplitz(c):
    return sl.toeplitz(np.asarray(c, dtype=np.float64))

# ---------------------------------------------------------------- base
def run_base():
    res = {}
    gam = np.loadtxt(ZEROS)
    tab = small_table()
    # code checks (registration checklist 5)
    g1 = float(g_small(1.0, tab)[0]); g2 = float(g_small(2.0, tab)[0])
    D1 = 3 * g1 - 2 * g2
    ys = np.array([1.5, 2.0, 7.3, 100.0, 12345.6])
    cp = g_small(ys, tab) / np.sqrt(ys); cz = zero_c(np.log(ys), gam)
    res['checks'] = {'c1': g1, 'c1_exact': C1, 'D1': D1, 'D1_ref': 0.187597, 'y': ys.tolist(),
                     'c_primes': cp.tolist(), 'c_zeros': cz.tolist(), 'max_diff': float(np.max(np.abs(cp - cz)))}
    print('checks', res['checks'])
    assert abs(g1 - C1) < 1e-12 and abs(g1 - 0.046191) < 1e-6 and abs(D1 - 0.187597) < 1e-6
    assert res['checks']['max_diff'] < 1e-5

    # grid checkpoints
    cps = {}
    for name, h in HS.items():
        cps[name] = np.exp(h * np.arange(nmax(h)))
    ally = np.unique(np.concatenate(list(cps.values())))
    S1 = np.zeros(len(ally), dtype=LD); S0 = np.zeros(len(ally), dtype=LD)

    # sup scan
    dec_edges = [2.0] + [10.0 ** e for e in range(1, 9)]
    nd = len(dec_edges) - 1
    dmax = [(-9.0, 0.0)] * nd; dmin = [(9.0, 0.0)] * nd
    s1 = LD(0); s0 = LD(0)
    prev = None                                   # last jump point of the previous block with its sums
    nloc = 0
    Bl, Al = LD(B0), LD(A0)
    count = 0
    for k, l in segments(YMAX):
        count += int(np.sum(l == np.log(k.astype(np.float64))))  # primes (not powers); rough count
        kf = k.astype(LD); ll = l.astype(LD)
        # recompute Lambda in long double for accuracy
        ll = np.where(l == np.log(k.astype(np.float64)), np.log(kf), ll)
        c1 = s1 + np.cumsum(ll / kf); c0 = s0 + np.cumsum(ll)
        # checkpoints inside this block: sums over n <= y
        lo_i = np.searchsorted(ally, float(k[0]), side='left'); hi_i = np.searchsorted(ally, float(k[-1]), side='right')
        # checkpoints before the first jump of the block but after the previous block keep the previous sums
        if prev is not None:
            a = np.searchsorted(ally, float(prev[0]), side='left')
            S1[a:lo_i] = prev[1]; S0[a:lo_i] = prev[2]
        idx = np.searchsorted(k, ally[lo_i:hi_i], side='right') - 1
        S1[lo_i:hi_i] = c1[idx]; S0[lo_i:hi_i] = c0[idx]
        # intervals [n_j, n_{j+1}) with sums (c1[j], c0[j]); include the interval from prev
        if prev is not None:
            n = np.concatenate([[prev[0]], kf]); a1 = np.concatenate([[prev[1]], c1]); a0 = np.concatenate([[prev[2]], c0])
        else:
            n, a1, a0 = kf, c1, c0
        # corner values
        nf = n.astype(np.float64)
        gc = a1 * n - a0 - n * np.log(n) + Bl * n + Al + T(nf).astype(LD)
        cc = (gc / np.sqrt(n)).astype(np.float64)
        # interior maxima: h(y) = y (S1 + B - 2 - ln y) + S0 - A = 0 on (n_j, n_{j+1})
        L, R = n[:-1], n[1:]
        b1, b0 = a1[:-1], a0[:-1]
        hL = L * (b1 + Bl - 2 - np.log(L)) + b0 - Al
        hR = R * (b1 + Bl - 2 - np.log(R)) + b0 - Al
        m = (hL > 0) & (hR < 0)
        y = (L[m] + R[m]) / 2; q1, q0 = b1[m], b0[m]
        for _ in range(4):
            hh = y * (q1 + Bl - 2 - np.log(y)) + q0 - Al
            y = y - hh / (q1 + Bl - 3 - np.log(y))
        y = np.minimum(np.maximum(y, L[m]), R[m])
        gi = q1 * y - q0 - y * np.log(y) + Bl * y + Al + T(y.astype(np.float64)).astype(LD)
        ci = (gi / np.sqrt(y)).astype(np.float64); yi = y.astype(np.float64)
        nloc += int(m.sum())
        allc = np.concatenate([cc, ci]); ally_ = np.concatenate([nf, yi])
        for d in range(nd):
            sel = (ally_ >= dec_edges[d]) & (ally_ <= dec_edges[d + 1])
            if not sel.any(): continue
            cs, yy = allc[sel], ally_[sel]
            j = int(np.argmax(cs)); 
            if cs[j] > dmax[d][0]: dmax[d] = (float(cs[j]), float(yy[j]))
            j = int(np.argmin(cs))
            if cs[j] < dmin[d][0]: dmin[d] = (float(cs[j]), float(yy[j]))
        s1, s0 = c1[-1], c0[-1]
        prev = (kf[-1], s1, s0)
    a = np.searchsorted(ally, float(prev[0]), side='left')
    S1[a:] = prev[1]; S0[a:] = prev[2]
    res['psi_1e8'] = float(s0); res['sumLn_1e8'] = float(s1); res['interior_maxima'] = nloc
    yl = ally.astype(LD)
    gl = S1 * yl - S0 - yl * np.log(yl) + Bl * yl + Al + T(ally).astype(LD)
    gl[0] = LD(C1)
    call = (gl / np.sqrt(yl)).astype(np.float64)
    res['decades'] = [{'lo': dec_edges[d], 'hi': dec_edges[d + 1], 'max_c_over_c1': dmax[d][0] / C1, 'at_max': dmax[d][1],
                       'min_c_over_c1': dmin[d][0] / C1, 'at_min': dmin[d][1]} for d in range(nd)]
    for r in res['decades']: print(r)
    # small y: local extrema on [1, 60] by a fine grid plus corners
    yy = np.unique(np.concatenate([np.linspace(1, 60, 590001), np.arange(2, 61).astype(float)]))
    cs = g_small(yy, tab) / np.sqrt(yy)
    loc = []
    for j in range(1, len(yy) - 1):
        if cs[j] > cs[j - 1] and cs[j] >= cs[j + 1]: loc.append(('max', float(yy[j]), float(cs[j] / C1)))
        if cs[j] < cs[j - 1] and cs[j] <= cs[j + 1]: loc.append(('min', float(yy[j]), float(cs[j] / C1)))
    res['local_extrema_to_60'] = loc
    print(loc[:16])
    # grids, spectra
    res['grids'] = {}
    for name, h in HS.items():
        idx = np.searchsorted(ally, cps[name])
        c = call[idx]
        res['grids'][name] = {'h': h, 'N': len(c), 'c': c.tolist()}
        cz = zero_c(h * np.arange(len(c)), gam)
        print(name, 'N', len(c), 'max |c_primes - c_zeros| off the diagonal', float(np.max(np.abs(c[1:] - cz[1:]))),
              'c(0) deficit of the zero sum', float(c[0] - cz[0]))
        res['grids'][name]['max_diff_zero_side'] = float(np.max(np.abs(c[1:] - cz[1:])))
        rows = []
        Ns = sorted(set([2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 185, 256, 369]) & set(range(2, len(c) + 1)) | {len(c)})
        for N in Ns:
            w, U = np.linalg.eigh(toeplitz(c[:N]))
            wz = np.linalg.eigvalsh(toeplitz(cz[:N]))
            rows.append({'N': N, 'lam_min': float(w[0]), 'lam_2': float(w[1]) if N > 1 else None, 'lam_max': float(w[-1]),
                         'lam_min_zeros40000': float(wz[0])})
            print('  N', N, 'lam_min %.6e' % w[0], 'lam_max %.4e' % w[-1], 'zeros: %.6e' % wz[0])
        res['grids'][name]['spectrum_rows'] = rows
        w, U = np.linalg.eigh(toeplitz(c))
        res['grids'][name]['eigenvalues_full'] = w.tolist()
        res['grids'][name]['lowest_vector'] = U[:, 0].tolist()
    json.dump(res, open(os.path.join(DATA, 'r215_base.json'), 'w'), indent=1)

# ---------------------------------------------------------------- rules
def q_prime(v, p):
    """kernel of a relative weight change of the prime p (all powers): e^(-v/2) ln p sum_k (e^v/p^k - 1)_+."""
    y = np.exp(np.asarray(v, dtype=np.float64)); out = np.zeros_like(y); q = float(p)
    while q <= y.max():
        out += np.maximum(y / q - 1, 0.0); q *= p
    return math.log(p) * out / np.sqrt(y)

def dg_move2(y, new=2.1):
    y = np.asarray(y, dtype=np.float64); out = np.zeros_like(y)
    for base, sgn in ((new, 1.0), (2.0, -1.0)):
        q = base
        while q <= y.max():
            out += sgn * math.log(base) * np.maximum(y / q - 1, 0.0); q *= base
    return out

def g_cramer(y, variant):
    y = np.asarray(y, dtype=np.float64); n = np.floor(y + 1e-12)
    H = np.concatenate([[0.0], np.cumsum(1.0 / np.arange(1, int(n.max()) + 1))])[n.astype(int)]
    LC = y * (H - 1) - (n - 1)
    if variant == 'C1': return LC - y * np.log(y) + B0 * y + A0 + T(y)
    return LC - y * np.log(y) + (2 - EG) * y + (C1 - (2 - EG))

def thresholds(P, M):
    mu = sl.eigh(P, M, eigvals_only=True)
    ep = -1 / mu[0] if mu[0] < 0 else math.inf
    em = -1 / mu[-1] if mu[-1] > 0 else -math.inf
    return ep, em

def two_vector(P, M, h):
    N = len(M); v = h * np.arange(N)
    a = np.exp(v / 2); b = np.exp(-v / 2); a /= np.linalg.norm(a); b /= np.linalg.norm(b)
    W = np.stack([a, b], axis=1)
    ep, em = thresholds(W.T @ P @ W, W.T @ M @ W)
    return ep, em, float(a @ M @ a), float(a @ M @ b)

def lmin(X): return float(np.linalg.eigvalsh(X)[0])

def first_fail(c):
    """smallest N with lambda_min(toeplitz(c[:N])) < 0, and whether all larger N fail too."""
    f = [N for N in range(1, len(c) + 1) if lmin(toeplitz(c[:N])) < 0]
    if not f: return None, None
    return f[0], f == list(range(f[0], len(c) + 1))

def scan_V(cfun, N, v0, v1, step=0.002):
    V = v0
    while V <= v1:
        c = cfun(np.linspace(0, V, N))
        if lmin(toeplitz(c)) < 0: return V
        V += step
    return None

def run_rules():
    base = json.load(open(os.path.join(DATA, 'r215_base.json')))
    gam = np.loadtxt(ZEROS); tab = small_table()
    res = {}; ok = {}
    grids = {k: (HS[k], np.array(base['grids'][k]['c'])) for k in HS}
    # R1, R2
    r1 = {}; r2 = {}
    for k, (h, c) in grids.items():
        lm = [lmin(toeplitz(c[:N])) for N in range(2, len(c) + 1)]
        r1[k] = {'min_over_N': min(lm), 'N_of_min': int(np.argmin(lm)) + 2, 'lam_min_Nmax': lm[-1]}
        cz = zero_c(h * np.arange(len(c)), gam)
        r2[k] = (lm[-1] - lmin(toeplitz(cz))) / 9.18e-5
    res['R1'] = r1; ok['R1'] = all(x['min_over_N'] > 0 for x in r1.values())
    res['R2'] = r2; ok['R2'] = all(0.5 <= x <= 1.5 for x in r2.values())
    # R3, R7: thresholds
    def S(h, Nm):
        return sorted({int(round(math.log(1e4) / h)) + 1, int(round(math.log(1e6) / h)) + 1, Nm})
    def block(kern, label):
        rows = []; good = True
        for k, (h, c) in grids.items():
            for N in S(h, len(c)):
                M = toeplitz(c[:N]); P = toeplitz(kern(h * np.arange(N)))
                ep, em = thresholds(P, M); wp, wm, ma, mab = two_vector(P, M, h)
                nl = [lmin(M + 0.9 * ep * P) > 0, lmin(M + 1.1 * ep * P) < 0, lmin(M + 0.9 * em * P) > 0, lmin(M + 1.1 * em * P) < 0]
                cond = float(np.linalg.cond(M))
                row = {'h': k, 'N': N, 'Y': math.exp((N - 1) * h), 'eps_plus': ep, 'eps_minus': em, 'W_plus': wp, 'W_minus': wm,
                       'ratio_plus': ep / wp, 'ratio_minus': em / wm, 'm_a': ma, 'm_ab': mab, 'nonlinear': nl, 'cond_M': cond}
                rows.append(row)
                good &= (ep > 0 > em) and math.isfinite(ep) and math.isfinite(em) and abs(ep) <= abs(wp) * (1 + 1e-9) \
                    and abs(em) <= abs(wm) * (1 + 1e-9) and 0.1 <= ep / wp <= 1 and 0.1 <= em / wm <= 1 and all(nl)
                print(label, k, N, '%.3e %.3e | W %.3e %.3e | ratios %.3f %.3f' % (ep, em, wp, wm, ep / wp, em / wm), nl)
        return rows, good
    rows2, g2 = block(lambda v: q_prime(v, 2), 'R3 p=2')
    h, c = grids['0.05']; sl_rows = []
    for n1 in range(80, 361, 20):
        N = n1 + 1; M = toeplitz(c[:N]); P = toeplitz(q_prime(h * np.arange(N), 2))
        ep, em = thresholds(P, M); sl_rows.append((n1 * h, ep, em))
    V = np.array([r[0] for r in sl_rows])
    sp = float(np.polyfit(V, np.log([r[1] for r in sl_rows]), 1)[0]); sm = float(np.polyfit(V, np.log([-r[2] for r in sl_rows]), 1)[0])
    last = [r for r in rows2 if r['h'] == '0.05' and r['N'] == 369][0]
    f_ok = 1.07e-8 <= last['eps_plus'] <= 3e-7 and 1.07e-8 <= -last['eps_minus'] <= 3e-7
    res['R3'] = {'rows': rows2, 'slope_rows': sl_rows, 'slope_plus': sp, 'slope_minus': sm, 'abcd': bool(g2),
                 'e': bool(-0.6 <= sp <= -0.4 and -0.6 <= sm <= -0.4), 'f': bool(f_ok)}
    ok['R3'] = bool(g2 and res['R3']['e'] and f_ok)
    print('R3 slopes', sp, sm, 'f', f_ok)
    rows3, _ = block(lambda v: q_prime(v, 3), 'expl p=3'); res['prime3_exploratory'] = rows3
    rowsB, gB = block(lambda v: np.exp(v / 2), 'R7 B')
    e_ok = True; rat = []
    for k in HS:
        b = [r for r in rowsB if r['h'] == k][-1]; e = [r for r in rows2 if r['h'] == k][-1]
        rr = (b['eps_plus'] / (e['eps_plus'] * math.log(2)), b['eps_minus'] / (e['eps_minus'] * math.log(2))); rat.append(rr)
        e_ok &= all(0.5 <= x <= 2 for x in rr)
    bl = [r for r in rowsB if r['h'] == '0.05' and r['N'] == 369][0]
    fB = abs(bl['eps_plus']) <= 9.2e-7 and abs(bl['eps_minus']) <= 9.2e-7
    res['R7'] = {'rows': rowsB, 'abcd': bool(gB), 'ratio_to_weight2': rat, 'e': bool(e_ok), 'f': bool(fB)}
    ok['R7'] = bool(gB and e_ok and fB); print('R7 e', rat, 'f', fB)
    # R4: prime 7 removed
    r4 = {'grid': {}}; pred = {'0.05': 41, '0.1': 21, '0.2': 11, 'ln2/4': 13}; g4 = True
    for k, (h, c) in grids.items():
        ct = c - q_prime(h * np.arange(len(c)), 7)
        Ns, allf = first_fail(ct); r4['grid'][k] = {'N_star': Ns, 'predicted': pred[k], 'all_larger_fail': allf}
        g4 &= (Ns == pred[k]) and bool(allf)
    c7 = lambda v: (g_small(np.exp(v), tab) / np.exp(v / 2)) - q_prime(v, 7)
    V40 = scan_V(c7, 40, math.log(7), math.log(8)); V2 = scan_V(c7, 2, math.log(7), math.log(8))
    r4['Ystar_40'] = math.exp(V40); r4['Ystar_2'] = math.exp(V2)
    g4 &= 7 < r4['Ystar_40'] <= 7.30 and 7.15 <= r4['Ystar_2'] <= 7.40 and r4['Ystar_40'] <= r4['Ystar_2']
    r4['Ystar_by_N'] = {N: math.exp(scan_V(c7, N, math.log(7), math.log(8))) for N in (2, 5, 10, 20, 40, 80, 160)}
    res['R4'] = r4; ok['R4'] = bool(g4); print('R4', r4)
    # R5: 2 -> 2.1
    def c21(v):
        y = np.exp(v); return (g_small(y, tab) + dg_move2(y)) / np.sqrt(y)
    r5 = {'Ystar_by_N': {N: (lambda V: math.exp(V) if V else None)(scan_V(c21, N, math.log(2), math.log(12))) for N in (2, 5, 10, 20, 40, 80, 160)}}
    r5['Ystar_40'] = r5['Ystar_by_N'][40]; r5['Ystar_2'] = r5['Ystar_by_N'][2]
    r5['grid'] = {k: first_fail(c + dg_move2(np.exp(h * np.arange(len(c)))) / np.exp(h * np.arange(len(c)) / 2)) for k, (h, c) in grids.items()}
    res['R5'] = r5; ok['R5'] = bool(4.41 <= r5['Ystar_2'] <= 5.0 and 2.0 < r5['Ystar_40'] <= 5.0 and r5['Ystar_40'] <= r5['Ystar_2'])
    print('R5', r5)
    # R6, R8: A and T
    apred = lambda h: h * h / (8 * math.pi ** 2) * (1.644934 * math.log(1 / h) + 0.937548)
    r6 = {}; r8 = {}; g6 = True; g8 = True
    for k, (h, c) in grids.items():
        v = h * np.arange(len(c)); e = np.exp(-v / 2); t = T(np.exp(v)) * e
        Ns = [8, 16, 32, 64, len(c)]
        al = [-float(sl.eigh(toeplitz(c[:N]), toeplitz(e[:N]), eigvals_only=True)[0]) for N in Ns]
        ta = [-float(sl.eigh(toeplitz(c[:N]), toeplitz(t[:N]), eigvals_only=True)[0]) for N in Ns]
        M = toeplitz(c)
        pa = [lmin(M + x * toeplitz(e)) > 0 for x in (0.01, 0.1, 1.0)]; pt = [lmin(M + x * toeplitz(t)) > 0 for x in (0.1, 1.0)]
        chk = [lmin(M + 0.9 * al[-1] * toeplitz(e)) > 0, lmin(M + 1.1 * al[-1] * toeplitz(e)) < 0,
               lmin(M + 0.9 * ta[-1] * toeplitz(t)) > 0, lmin(M + 1.1 * ta[-1] * toeplitz(t)) < 0]
        r6[k] = {'N': Ns, 'alpha_minus': al, 'a_pred': apred(h), 'ratio': -al[-1] / apred(h), 'positive_alpha_psd': pa, 'nonlinear': chk[:2]}
        r8[k] = {'N': Ns, 'tau_minus': ta, 'tau_over_alpha': ta[-1] / al[-1], 'positive_tau_psd': pt, 'nonlinear': chk[2:]}
        mono = lambda x: all(abs(x[i + 1]) <= abs(x[i]) * (1 + 1e-12) for i in range(len(x) - 1))
        g6 &= all(pa) and al[-1] < 0 and mono(al) and 0.1 <= r6[k]['ratio'] <= 3
        g8 &= all(pt) and ta[-1] < 0 and mono(ta) and 3 <= r8[k]['tau_over_alpha'] <= 40
    res['R6'] = r6; res['R8'] = r8; ok['R6'] = bool(g6); ok['R8'] = bool(g8); print('R6', r6); print('R8', r8)
    # R9: Cramer
    r9 = {}; g9 = True; lim = {'0.05': 23, '0.1': 12, '0.2': 7, 'ln2/4': 8}
    for k, (h, c) in grids.items():
        v = h * np.arange(min(len(c), int(math.log(9e4) / h))); y = np.exp(v)
        n1, a1 = first_fail(g_cramer(y, 'C1') / np.sqrt(y)); n3, a3 = first_fail(g_cramer(y, 'C3') / np.sqrt(y))
        r9[k] = {'C1_N_star': n1, 'C1_all_larger_fail': a1, 'C3_N_star': n3, 'C3_all_larger_fail': a3, 'N_checked_to': len(v)}
        g9 &= n1 is not None and n1 <= lim[k] and bool(a1) and n3 == 2
    res['R9'] = r9; ok['R9'] = bool(g9); print('R9', r9)
    # R10: division sum rule
    def Dsum(y, A=A0, tau=1.0):
        n = np.arange(1, int(math.floor(y)) + 1); return float(np.sum(g_small(y / n, tab, A=A, tau=tau)))
    tau1 = 2 - math.log(2) - math.pi ** 2 / 8
    r10 = []; g10 = True
    for y in (10.5, 100.3, 1000.7, 5000.0, 10000.25, 99999.5):
        f = y - math.floor(y); bd = (math.log(y) + 5) / y
        r0 = Dsum(y) - I0 * y + C1 * (f - 0.5)
        rA = Dsum(y, A=A0 + 0.1) - (I0 + 0.1) * y + (C1 + 0.1) * (f - 0.5)
        rT = Dsum(y, tau=1.5) - (I0 + 0.5 * tau1) * y + (C1 + 0.5 * (1 - math.log(2))) * (f - 0.5)
        r10.append({'y': y, 'Res': r0, 'bound': bd, 'Res_A_plus_0.1': rA, 'Res_T_1.5': rT})
        g10 &= abs(r0) <= bd and abs(rA + 0.05) <= bd and abs(rT) <= 1.5 * bd
    res['R10'] = r10; ok['R10'] = bool(g10); print('R10', r10)
    res['outcome'] = ok; print(ok)
    json.dump(res, open(os.path.join(DATA, 'r215.json'), 'w'), indent=1, default=lambda o: o if not isinstance(o, np.generic) else o.item())

if __name__ == '__main__':
    if sys.argv[1] == 'base': run_base()
    elif sys.argv[1] == 'rules': run_rules()
