#!/usr/bin/env python3
"""Round 216: third and fourth cumulants of the prime error in ln-mean.

E(x) = (psi(x) - x)/sqrt(x),  M_delta(x)/sqrt(x) = (psi((1+delta)x) - psi(x) - delta x)/sqrt(x)
     = sqrt(1+delta) E((1+delta)x) - E(x).

Phases (run in this order; the pre-registration is committed between `zeros` and `primes`):
  theory : closed forms (sum 1/|rho|^4, sum |w_rho|^4), K(delta), corners, checks against 40,000 zeros
  zeros  : finite-range prediction on the grid from the zeros; random-phase null (200 draws)
  sieve  : psi on the grid from a segmented sieve (prints only pi(1e9), psi(1e6): code checks)
  primes : the estimates on the primes and the registered rules
Usage: r216.py <phase> <scratch dir>
Conventions: rho = 1/2 + i gamma; "all" = both signs of gamma; "pos" = gamma > 0.
"""
import sys, json, math, os, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ZEROS = os.path.join(HERE, '..', '..', 'data', 'riemann', 'zeros_40000_flint.txt')
OUT = os.path.join(HERE, '..', '..', 'data', 'study')
EG = 0.5772156649015329
G1 = -0.07281584548367672          # Stieltjes gamma_1: zeta(s) = 1/(s-1) + EG - G1 (s-1) + ...
PI = math.pi
C1 = 2 + EG - math.log(4 * PI)     # sum over all rho of 1/|rho|^2 (RH) = ln-mean of E^2
SIG2 = 1 + EG ** 2 + 2 * G1 - PI ** 2 / 8      # sum over all rho of 1/rho^2
S4E = 6 + 2 * EG + 2 * EG ** 2 + 4 * G1 - PI ** 2 / 4 - 2 * math.log(4 * PI)   # sum_all 1/|rho|^4 (RH)

# grid: u_j = ln(1e6) + j h, h = ln(2)/1386 (ratio 1.00050023); base points j = 1..N, x_j <= 1e10
H = math.log(2) / 1386
U0 = math.log(1e6)
N = int(math.floor(math.log(1e4) / H + 1e-9))
SHIFT = {0.1: 191, 0.5: 811, 1.0: 1386, 2.0: 2197}      # (1+delta_k) = exp(k h)
NEXT = N + 2197                                           # grid indices 0..NEXT
DELTAS_K = [0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 3.0]


def _lambda_table(n):
    la = np.zeros(n + 1)
    sv = np.ones(n + 1, dtype=bool)
    for p in range(2, n + 1):
        if sv[p]:
            sv[2 * p::p] = False
            q = p
            while q <= n:
                la[q] = math.log(p); q *= p
    return la


_LA = _lambda_table(20000)
_KK = np.arange(1, 200001, dtype=float)


def mang(n):
    return float(_LA[n])


def Dfrak(d):
    y = 1 + d
    s = sum(mang(n) * (y / n - 1) for n in range(2, int(math.floor(y + 1e-12)) + 1))
    return (math.log(1 / d) - EG - math.log(2 * PI) + 2 * math.log(y)
            + (2 + d) / d * math.log(1 + d / 2) - 2 / d * s)


def Phi(z):
    """sum over all rho of z^rho / (rho (1 - rho))^2, z >= 1 (no hypothesis)."""
    L = math.log(z)
    eta1 = EG ** 2 + 2 * G1
    b1 = eta1 - PI ** 2 / 12
    triv = float(np.sum(np.exp(-2 * _KK * L) / (2 * _KK * (2 * _KK + 1)) ** 2))   # 2e5 terms, remainder < 1e-17
    pr = 0.0
    for n in range(2, int(math.floor(z + 1e-12)) + 1):
        la = mang(n)
        if la:
            t = z / n
            pr += la * ((1 + t) * math.log(t) - 2 * (t - 1))
    return (z * (L * L / 2 - (2 + EG) * L + 3 + 2 * EG + eta1)
            - (L + 2) * math.log(2 * PI) + b1 - triv - pr)


def S4(d):
    """sum over all rho of H_delta(rho)^2 ( = sum_all |w_rho|^4 under RH)."""
    y = 1 + d
    return (y * y + 4 * y + 1) * Phi(1.0) - 4 * (1 + y) * Phi(y) + 2 * Phi(y * y)


def Kclosed(d):
    return -3 * S4(d) / (d * Dfrak(d)) ** 2


def load_zeros():
    return np.loadtxt(ZEROS)


def cumulants(Y):
    m1 = Y.mean(); c = Y - m1
    k2 = (c ** 2).mean(); k3 = (c ** 3).mean(); k4 = (c ** 4).mean() - 3 * k2 ** 2
    return dict(m1=float(m1), k2=float(k2), k3=float(k3), k4=float(k4),
                g1=float(k3 / k2 ** 1.5), g2=float(k4 / k2 ** 2),
                m4=float((Y ** 4).mean()), m6=float((Y ** 6).mean()), m2=float((Y ** 2).mean()))


def stats_from_E(E):
    """E on grid indices 0..NEXT -> cumulants of E and M_delta on base points 1..N."""
    out = {'E': cumulants(E[1:N + 1])}
    for d, k in SHIFT.items():
        Y = math.exp(k * H / 2) * E[1 + k:N + 1 + k] - E[1:N + 1]
        out['M%g' % d] = cumulants(Y)
    return out


def E_zero_direct(g, nz):
    """-2 Re sum_{first nz gamma > 0} e^{i gamma u}/rho  + deterministic terms, on grid 0..NEXT."""
    g = g[:nz]
    a = -2.0 / (0.5 + 1j * g)
    step = np.exp(1j * g * H)
    E = np.empty(NEXT + 1)
    for j in range(NEXT + 1):
        if j % 500 == 0:
            ph = np.exp(1j * g * (U0 + j * H))
        E[j] = (a * ph).real.sum()
        ph = ph * step
    return E + det_terms()


def det_terms():
    x = np.exp(U0 + H * np.arange(NEXT + 1))
    return (-math.log(2 * PI) - 0.5 * np.log1p(-x ** -2.0)) / np.sqrt(x)


LFFT = 1 << 22


def E_zero_fft(g, theta):
    """random-phase model: frequencies rounded to the FFT grid (phase drift <= pi NEXT/LFFT over the window)."""
    b = np.rint(g * H * LFFT / (2 * PI)).astype(np.int64) % LFFT
    A = np.zeros(LFFT, dtype=np.complex128)
    np.add.at(A, b, -2.0 / (0.5 + 1j * g) * np.exp(1j * theta))
    e = np.fft.ifft(A)[:NEXT + 1].real * LFFT
    return e + det_terms()


def phase_theory(scr):
    import mpmath as mp
    res = {}
    g = load_zeros()
    T = float(g[-1])
    # --- constants
    res['c1'] = C1; res['sigma2'] = SIG2; res['S4E_closed'] = S4E; res['Phi1'] = Phi(1.0)
    s2 = float(2 * np.sum(1 / (0.25 + g ** 2)))
    s4 = float(2 * np.sum(1 / (0.25 + g ** 2) ** 2))
    sig2z = float(2 * np.sum(((0.5 - 1j * g) ** 2 / (0.25 + g ** 2) ** 2).real))
    tail2 = (math.log(T / (2 * PI)) + 1) / (PI * T)             # 2 sum_{gamma>T} 1/gamma^2 by N'(t) = ln(t/2pi)/2pi
    tail4 = (math.log(T / (2 * PI)) + 1 / 3) / (3 * PI * T ** 3)
    res['c1_zeros'] = s2; res['c1_tail_est'] = tail2; res['c1_gap'] = C1 - s2
    res['S4E_zeros'] = s4; res['S4E_tail_est'] = tail4; res['S4E_gap'] = S4E - s4
    res['sigma2_zeros'] = sig2z
    res['K_E'] = -3 * S4E / C1 ** 2
    res['kappa4_E'] = -3 * S4E
    # mpmath cross-check of the constants entering Phi
    mp.mp.dps = 30
    z2 = mp.diff(mp.zeta, 0, 2)
    res['b1_mp'] = float(-(z2 / mp.zeta(0)) + (mp.diff(mp.zeta, 0) / mp.zeta(0)) ** 2)
    res['b1'] = EG ** 2 + 2 * G1 - PI ** 2 / 12
    res['gamma1_mp'] = float(mp.stieltjes(1))
    print('c1 = %.10f  zeros %.10f  gap %.3e  tail est %.3e' % (C1, s2, C1 - s2, tail2))
    print('sigma2 = %.10f  zeros(40000) %.10f' % (SIG2, sig2z))
    print('sum_all 1/|rho|^4 closed %.12e  zeros %.12e  gap %.2e (tail est %.2e)  Phi(1) %.12e' % (S4E, s4, S4E - s4, tail4, Phi(1.0)))
    print('K_E = %.6f  kappa4_E = %.6e' % (res['K_E'], res['kappa4_E']))
    print('b1 %.10f mp %.10f' % (res['b1'], res['b1_mp']))
    print('D(1) = %.6f' % Dfrak(1.0))
    res['D1'] = Dfrak(1.0)
    # --- K(delta) table: closed form against zeros
    rows = []
    for d in DELTAS_K + [math.exp(k * H) - 1 for k in SHIFT.values()]:
        y = 1 + d
        w2 = np.abs((y ** (0.5 + 1j * g) - 1) / (0.5 + 1j * g)) ** 2
        z2s = float(2 * w2.sum()); z4s = float(2 * (w2 ** 2).sum())
        t4 = (1 + math.sqrt(y)) ** 4 * tail4          # bound on the tail of sum_all |w|^4
        t2 = (1 + y) * tail2                           # estimate of the tail of sum_all |w|^2 (mean of |y^rho - 1|^2 = 1 + y)
        Kz = -3 * z4s / (z2s + t2) ** 2
        row = dict(delta=d, dD=d * Dfrak(d), sum2_zeros=z2s, tail2_est=t2, S4_closed=S4(d), S4_zeros=z4s,
                   tail4_bound=t4, K_closed=Kclosed(d), K_zeros=Kz, K_zeros_notail=-3 * z4s / z2s ** 2)
        rows.append(row)
        print('delta %.6f  dD %.8f (zeros %.8f + tail %.2e)  S4 closed %.10e zeros %.10e (diff %.1e, bound %.1e)  K closed %.6f zeros %.6f'
              % (d, row['dD'], z2s, t2, row['S4_closed'], z4s, row['S4_closed'] - z4s, t4, row['K_closed'], Kz))
    res['K_table'] = rows
    # --- Phi against zeros at a few z
    ph = []
    for z in [1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 7.3, 9.0, 16.0]:
        pz = float(2 * np.sum((z ** (0.5 + 1j * g) / (0.25 + g ** 2) ** 2).real))
        ph.append(dict(z=z, closed=Phi(z), zeros=pz, bound=math.sqrt(z) * tail4))
        print('Phi(%.1f) closed %.12e zeros %.12e diff %.1e (bound %.1e)' % (z, Phi(z), pz, Phi(z) - pz, math.sqrt(z) * tail4))
    res['Phi_check'] = ph
    # --- corners.  (a) K'(delta) jump at delta = n - 1 (from D): one-sided slopes, step 1e-4
    st = 1e-4
    cor = []
    for n in [2, 3, 4, 5]:
        d0 = n - 1
        jr = (Kclosed(d0 + st) - Kclosed(d0)) / st; jl = (Kclosed(d0) - Kclosed(d0 - st)) / st
        JD = -2 * mang(n) / (n * (n - 1))
        pred = -2 * Kclosed(d0) * JD / Dfrak(d0)
        cor.append(dict(n=n, delta0=d0, slope_jump_fd=jr - jl, slope_jump_pred=pred))
        print('K slope jump at delta = %d: finite difference (step %.0e) %.5f  predicted -2 K J/D = %.5f' % (d0, st, jr - jl, pred))
    res['K_corners'] = cor
    # (b) third derivative of S4: jump +4(1+n)Lambda(n)/n^3 at delta = n-1, -16 Lambda(n)/n^(3/2) at sqrt(n)-1
    st = 5e-4
    def d3(f, x, sgn):       # one-sided third difference, step st
        return sgn * (f(x + 3 * sgn * st) - 3 * f(x + 2 * sgn * st) + 3 * f(x + sgn * st) - f(x)) / st ** 3
    c3 = []
    # at delta = n - 1 both y = n and y^2 = n^2 are prime powers: total jump 4 (n - 3) Lambda(n)/n^3
    for lab, d0, pred in ([('n=%d' % n, n - 1.0, 4 * (n - 3) * mang(n) / n ** 3) for n in (2, 3, 4, 5)]
                          + [('sqrt %d' % n, math.sqrt(n) - 1, -16 * mang(n) / n ** 1.5) for n in (2, 3, 5, 7, 8)]
                          + [('control', 0.3, 0.0), ('control', 0.9, 0.0)]):
        jmp = d3(S4, d0, 1) - d3(S4, d0, -1)
        c3.append(dict(label=lab, delta0=d0, jump_fd=jmp, jump_pred=pred, step=st))
        print('S4 third-derivative jump at delta = %.5f (%s): fd (step %.0e) %.4f  predicted %.4f' % (d0, lab, st, jmp, pred))
    res['S4_third_corners'] = c3
    # dense K curve for the note
    res['K_curve'] = [[d, Kclosed(d)] for d in [0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.4142, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 10, 30, 100]]
    for d, k in res['K_curve']:
        print('K(%g) = %.5f' % (d, k))
    json.dump(res, open(os.path.join(OUT, 'r216_theory.json'), 'w'), indent=1)


def phase_zeros(scr):
    """finite-range prediction from the zeros on the grid, and the random-phase null."""
    g = load_zeros()
    res = dict(h=H, N=N, NEXT=NEXT, shifts={str(d): k for d, k in SHIFT.items()},
               deltas_k={str(d): math.exp(k * H) - 1 for d, k in SHIFT.items()})
    E40 = E_zero_direct(g, 40000)
    E20 = E_zero_direct(g, 20000)
    np.save(os.path.join(scr, 'E_zero40.npy'), E40)
    res['pred40'] = stats_from_E(E40); res['pred20'] = stats_from_E(E20)
    # FFT model check: the true phases gamma * U0 must reproduce the direct sum
    Ef = E_zero_fft(g, g * U0)
    res['fft_check_maxdiff'] = float(np.abs(Ef - E40).max())
    res['fft_check_stats'] = stats_from_E(Ef)
    print('FFT model with the true phases: max |E_fft - E_direct| = %.3e' % res['fft_check_maxdiff'])
    # tails (sums over all rho beyond the 40,000th zero): exact from the closed forms
    tails = {'E': C1 - float(2 * np.sum(1 / (0.25 + g ** 2)))}
    for d, k in SHIFT.items():
        dk = math.exp(k * H) - 1
        w2 = np.abs(((1 + dk) ** (0.5 + 1j * g) - 1) / (0.5 + 1j * g)) ** 2
        tails['M%g' % d] = dk * Dfrak(dk) - float(2 * w2.sum())
    res['tail_var'] = tails
    # registered tolerances for primes against zeros (5 sigma of the white-tail model)
    tol = {}
    for key, c in res['pred40'].items():
        sr = math.sqrt(tails[key]); rn = math.sqrt(N)
        tol[key] = dict(k2=5 * (2 * math.sqrt(c['m2']) * sr + math.sqrt(2) * tails[key]) / rn + 1e-9,
                        k3=5 * 3 * math.sqrt(c['m4']) * sr / rn + 1e-9,
                        k4=5 * (4 * math.sqrt(c['m6']) + 12 * c['m2'] ** 1.5) * sr / rn + 1e-9)
    res['tol'] = tol
    # LI limits
    lim = {'E': dict(k2=C1, k4=-3 * S4E, K=-3 * S4E / C1 ** 2)}
    for d, k in SHIFT.items():
        dk = math.exp(k * H) - 1
        lim['M%g' % d] = dict(k2=dk * Dfrak(dk), k4=-3 * S4(dk), K=Kclosed(dk))
    res['limit'] = lim
    # random-phase null
    rng = np.random.default_rng(216)
    draws = {key: {q: [] for q in ('m1', 'k2', 'k3', 'k4', 'g1', 'g2')} for key in res['pred40']}
    for it in range(200):
        st = stats_from_E(E_zero_fft(g, rng.uniform(0, 2 * PI, g.size)))
        for key in st:
            for q in draws[key]:
                draws[key][q].append(st[key][q])
    res['null'] = draws
    for key in res['pred40']:
        a, b = res['pred40'][key], res['pred20'][key]
        nl = draws[key]
        print('%-5s pred40: m1 %+.5f k2 %.6f k3 %+.3e k4 %+.3e g1 %+.4f g2 %+.4f | 40-20: k3 %+.1e k4 %+.1e | tol k2 %.1e k3 %.1e k4 %.1e'
              % (key, a['m1'], a['k2'], a['k3'], a['k4'], a['g1'], a['g2'], a['k3'] - b['k3'], a['k4'] - b['k4'],
                 tol[key]['k2'], tol[key]['k3'], tol[key]['k4']))
        print('      limit k2 %.6f K %+.4f | null g1: mean %+.4f sd %.4f  g2: mean %+.4f sd %.4f  frac(g2<0) %.3f | pct of pred40 in null: g1 %.1f g2 %.1f'
              % (lim[key]['k2'], lim[key]['K'], np.mean(nl['g1']), np.std(nl['g1']), np.mean(nl['g2']), np.std(nl['g2']),
                 np.mean(np.array(nl['g2']) < 0), 100 * np.mean(np.array(nl['g1']) < a['g1']), 100 * np.mean(np.array(nl['g2']) < a['g2'])))
    json.dump(res, open(os.path.join(OUT, 'r216_zero.json'), 'w'), indent=0)


def small_primes(n):
    sv = np.ones(n + 1, dtype=bool); sv[:2] = False
    for p in range(2, int(n ** 0.5) + 1):
        if sv[p]:
            sv[p * p::p] = False
    return np.nonzero(sv)[0]


def phase_sieve(scr):
    """psi(x_j) = sum_{n <= x_j} Lambda(n) on the grid j = 0..NEXT; odd-only segmented sieve."""
    x = np.exp(U0 + H * np.arange(NEXT + 1))
    XMAX = int(x[-1]) + 2
    base = small_primes(int(XMAX ** 0.5) + 1)
    odd = base[1:]
    SEG = 1 << 24                       # numbers per segment (odd only: 2^23 flags)
    theta = np.zeros(NEXT + 1)          # sum of ln p, p <= x_j
    run = 0.0; cnt = 0; pi9 = None; th6 = None
    lo = 0
    while lo < XMAX:
        hi = min(lo + SEG, XMAX)
        fl = np.ones((hi - lo) // 2, dtype=bool)        # flag i <-> lo + 2 i + 1
        for p in odd:
            pp = int(p) * int(p)
            if pp >= hi:
                break
            st = max(pp, ((lo + p - 1) // p) * p)
            if st % 2 == 0:
                st += p
            fl[(st - lo) // 2::p] = False
        pr = lo + 2 * np.nonzero(fl)[0] + 1
        if lo == 0:
            pr = np.concatenate(([2], pr[1:]))          # drop 1, add 2
        cs = run + np.cumsum(np.log(pr.astype(np.float64)))
        j0 = np.searchsorted(x, lo, 'left'); j1 = np.searchsorted(x, hi, 'left')   # grid points in [lo, hi)
        idx = np.searchsorted(pr, x[j0:j1], 'right')
        theta[j0:j1] = np.where(idx > 0, cs[np.maximum(idx - 1, 0)], run)
        if lo < 10 ** 6 <= hi:
            i6 = np.searchsorted(pr, 10 ** 6, 'right'); th6 = float(cs[i6 - 1])
        if lo < 10 ** 9 <= hi:
            pi9 = cnt + int(np.searchsorted(pr, 10 ** 9, 'right'))
        run = float(cs[-1]); cnt += pr.size
        lo = hi
    # prime powers p^k, k >= 2
    pw = []; lg = []
    for p in base:
        q = int(p) * int(p)
        while q <= XMAX:
            pw.append(q); lg.append(math.log(p)); q *= int(p)
    o = np.argsort(pw); pw = np.array(pw)[o]; cl = np.concatenate(([0.0], np.cumsum(np.array(lg)[o])))
    psi = theta + cl[np.searchsorted(pw, x, 'right')]
    psi6 = th6 + cl[np.searchsorted(pw, 10 ** 6, 'right')]
    np.save(os.path.join(scr, 'psi_grid.npy'), psi)
    print('code checks: pi(1e9) = %d (must be 50847534); psi(1e6) = %.6f (must be 999586.597); theta(1e6) = %.6f (998484.175)' % (pi9, psi6, th6))
    json.dump(dict(pi_1e9=pi9, psi_1e6=psi6, theta_1e6=th6, XMAX=XMAX), open(os.path.join(scr, 'sieve_checks.json'), 'w'))


def phase_primes(scr):
    """the registered estimates on the primes (rules RA, RB; RC reported)."""
    z = json.load(open(os.path.join(OUT, 'r216_zero.json')))
    psi = np.load(os.path.join(scr, 'psi_grid.npy'))
    x = np.exp(U0 + H * np.arange(NEXT + 1))
    E = (psi - x) / np.sqrt(x)
    st = stats_from_E(E)
    res = dict(primes=st, checks=json.load(open(os.path.join(scr, 'sieve_checks.json'))), RA={}, RB={}, RC={})
    okA = True; okB = True; out95 = 0
    for key in st:
        a = st[key]; b = z['pred40'][key]; t = z['tol'][key]; V = z['tail_var'][key]
        d2 = a['k2'] - b['k2'] - V; d3 = a['k3'] - b['k3']; d4 = a['k4'] - b['k4']
        ra = dict(d_k2=d2, d_k3=d3, d_k4=d4, tol=t, ok=[abs(d2) <= t['k2'], abs(d3) <= t['k3'], abs(d4) <= t['k4']])
        okA &= all(ra['ok']); res['RA'][key] = ra
        rb = {}
        for q in ('g1', 'g2'):
            nl = np.array(z['null'][key][q])
            pc = 100 * float(np.mean(nl < a[q])); rb[q] = pc
            okB &= 0 < pc < 100; out95 += (pc < 2.5 or pc > 97.5)
            res['RC'].setdefault(key, {})[q] = float((a[q] - (0 if q == 'g1' else z['limit'][key]['K'])) / nl.std())
        res['RB'][key] = rb
        print('%-5s primes: m1 %+.5f k2 %.6f k3 %+.4e k4 %+.4e g1 %+.4f g2 %+.4f' % (key, a['m1'], a['k2'], a['k3'], a['k4'], a['g1'], a['g2']))
        print('      zeros : m1 %+.5f k2 %.6f k3 %+.4e k4 %+.4e g1 %+.4f g2 %+.4f' % (b['m1'], b['k2'] + V, b['k3'], b['k4'], b['g1'], b['g2']))
        print('      RA diff/tol: k2 %+.2e/%.2e  k3 %+.2e/%.2e  k4 %+.2e/%.2e  %s | RB pct g1 %.1f g2 %.1f | RC z: g1 %+.2f g2-K %+.2f'
              % (d2, t['k2'], d3, t['k3'], d4, t['k4'], ra['ok'], rb['g1'], rb['g2'], res['RC'][key]['g1'], res['RC'][key]['g2']))
    # pointwise agreement of E (information)
    Ez = np.load(os.path.join(scr, 'E_zero40.npy'))
    res['pointwise_rms'] = float(np.sqrt(np.mean((E - Ez) ** 2))); res['pointwise_tail_rms_pred'] = math.sqrt(z['tail_var']['E'])
    print('rms(E_primes - E_zeros) = %.5f (white-tail model: %.5f)' % (res['pointwise_rms'], res['pointwise_tail_rms_pred']))
    res['RA_pass'] = bool(okA); res['RB_pass'] = bool(okB); res['RB_outside_central95'] = int(out95)
    print('RA', 'PASS' if okA else 'FAIL', '| RB', 'PASS' if okB else 'FAIL', '| outside central 95 %:', out95)
    def cl(o):
        if isinstance(o, dict): return {k: cl(v) for k, v in o.items()}
        if isinstance(o, list): return [cl(v) for v in o]
        if isinstance(o, (np.bool_,)): return bool(o)
        return o
    json.dump(cl(res), open(os.path.join(OUT, 'r216_primes.json'), 'w'), indent=1)


if __name__ == '__main__':
    ph = sys.argv[1]; scr = sys.argv[2]
    t0 = time.time()
    globals()['phase_' + ph](scr)
    print('phase %s done in %.1f s' % (ph, time.time() - t0))
