#!/usr/bin/env python3
"""Round 219: the crossover between the short-interval and the long-interval variance of primes.

Local law (derived in variance/CROSSOVER_23DEC.md):
    E (psi(x + H) - psi(x) - H)^2 / H  =  D(H/x) + e(H)
D = fact 2050 (zeros, RH), e(H) = f(H) + ln H - 2 + gamma + ln 2pi with
f(H) = (2/H) sum_{1 <= h < H} (H - h)(S(h) - 1), S the twin singular series (Hardy-Littlewood); e -> 0.

Phases (in this order; the pre-registration is committed between `zeros` and `sieve`):
  theory : constants, D from the 40,000 zeros with tail, e(H), dictionary of conventions, cell predictions
  zeros  : off-diagonal finite-window term from the zeros (Hann windows), its random-phase variance
  sieve  : one segmented pass to 3e10: psi on the geometric grid, Lambda-sums in cells of 1000,
           small-H statistics on [1.008e9, 1.2e9]; prints only the code checks
  primes : the estimates on the primes and the registered rules
Usage: r219.py <theory|zeros|sieve|primes> <scratch dir>
Conventions: psi includes prime powers, psi(x) = sum_{n <= x} Lambda(n) (no half-weights); the mean
subtracted is the interval length (H or delta x); rho = 1/2 + i gamma.
"""
import sys, json, math, os, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ZEROS = os.path.join(HERE, '..', '..', 'data', 'riemann', 'zeros_40000_flint.txt')
OUT = os.path.join(HERE, '..', '..', 'data', 'study')
EG = 0.5772156649015329
PI = math.pi
C1 = 2 + EG - math.log(4 * PI)
CMS = 1 - EG - math.log(2 * PI)          # local constant: D(delta) - ln(1/delta) -> CMS
C2TW = 0.6601618158468695739             # twin prime constant

# geometric grid: x_j = 1e6 exp(j s), s = ln 2 / 2^18
OCT = 1 << 18
S = math.log(2) / OCT
U0 = math.log(1e6)
XTOP = 3e10
NG = int(math.floor(math.log(XTOP / 1e6) / S))           # grid indices 0..NG
KSH = {1e-5: 4, 1e-4: 38, 1e-3: 378, 1e-2: 3763, 1e-1: 36046, 1.0: OCT}   # delta_k = exp(k s) - 1
DNOM = [1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0]
LIN = 1000                                # linear cells
SEG = 16000000
XMAX = 30000000000
SMALL_LO, SMALL_HI = 63 * SEG, 75 * SEG   # [1.008e9, 1.2e9)
HSMALL = [1, 2, 3, 4, 6, 8, 12, 16, 30, 64, 100, 300, 1000, 3000]
CH = 4000000                              # chunk for the small-H statistic (48 blocks)
HFIX = [1000, 10000, 100000, 1000000]
FIXWIN = [('0-1e10', 0, 10 ** 10), ('0-2e10', 0, 2 * 10 ** 10), ('1e10-2e10', 10 ** 10, 2 * 10 ** 10),
          ('chk0-2e7', 0, 2 * 10 ** 7)]      # the last one is for the check script only, not in a rule


def dk(d):
    return math.exp(KSH[d] * S) - 1


def windows():
    """(name, j0, n, Lw): Hann windows of n base points starting at grid index j0."""
    w = []
    for k in range(14):
        w.append(('dy%02d' % k, k * OCT, OCT, math.log(2)))
    for k in range(3):
        w.append(('x16_%d' % k, 4 * k * OCT, 4 * OCT, 4 * math.log(2)))
    nl = int(math.floor(math.log(1e4) / S))
    w.append(('long', 0, nl, nl * S))
    return w


def cell_ok(name, j0, n, d):
    return j0 + n - 1 + KSH[d] <= NG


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


_LA = _lambda_table(2000)


def Dfrak(d):
    y = 1 + d
    s = sum(_LA[n] * (y / n - 1) for n in range(2, int(math.floor(y + 1e-12)) + 1))
    return (math.log(1 / d) - EG - math.log(2 * PI) + 2 * math.log(y)
            + (2 + d) / d * math.log(1 + d / 2) - 2 / d * s)


def Dvec(d):
    """D for an array of delta < 1 (no prime term) or any delta (loop)."""
    d = np.asarray(d, dtype=float)
    out = np.empty(d.shape)
    sm = d < 1
    ds = d[sm]
    out[sm] = (np.log(1 / ds) - EG - math.log(2 * PI) + 2 * np.log1p(ds) + (2 + ds) / ds * np.log1p(ds / 2))
    if (~sm).any():
        out[~sm] = [Dfrak(float(v)) for v in d[~sm]]
    return out


def small_primes(n):
    sv = np.ones(n + 1, dtype=bool); sv[:2] = False
    for p in range(2, int(n ** 0.5) + 1):
        if sv[p]:
            sv[p * p::p] = False
    return np.nonzero(sv)[0]


NS = 2000000


class Efun:
    """e(H) = f(H) + ln H - 2 + gamma + ln 2pi, f(H) = (2/H) sum_{1<=h<H} (H-h)(S(h)-1); e = 0 beyond NS."""
    def __init__(self):
        sg = np.zeros(NS + 1)
        sg[2::2] = 2 * C2TW
        for p in small_primes(NS)[1:]:
            sg[p::p] *= (p - 1.0) / (p - 2.0)
        self.S = sg
        t = sg - 1.0; t[0] = 0.0
        self.A = np.cumsum(t)                       # A[n] = sum_{h<=n} (S(h)-1)
        self.B = np.cumsum(t * np.arange(NS + 1))   # B[n] = sum_{h<=n} h (S(h)-1)

    def f(self, H):
        H = np.asarray(H, dtype=float)
        n = np.minimum(np.ceil(H).astype(np.int64) - 1, NS)
        n = np.maximum(n, 0)
        return 2 * (H * self.A[n] - self.B[n]) / H

    def e(self, H):
        H = np.asarray(H, dtype=float)
        v = self.f(H) + np.log(H) - 2 + EG + math.log(2 * PI)
        return np.where(H > NS, 0.0, v)


def load_zeros():
    return np.loadtxt(ZEROS)


def w2(g, d):
    y = 1 + d
    return ((1 + y) - 2 * math.sqrt(y) * np.cos(g * math.log(y))) / (0.25 + g * g)


def D_from_zeros(g, d):
    """(1/delta) sum over all rho of |w_rho|^2: 40,000 zeros + tail from the smooth density + S(T) term."""
    import mpmath as mp
    mp.mp.dps = 25
    T = float(g[-1]); y = 1 + d; u = math.log(y)
    head = 2 * float(np.sum(w2(g, d))) / d
    dens = lambda t: (mp.log(t / (2 * mp.pi)) / (2 * mp.pi))
    smooth = mp.quad(lambda t: (1 + y) / (mp.mpf(0.25) + t * t) * dens(t), [T, 10 * T, 1000 * T, mp.inf])
    F = lambda t: dens(t) / (mp.mpf(0.25) + t * t)
    if u * T > 500:      # integration by parts: int_T^inf cos(ut) F = -sin(uT) F/u - cos(uT) F'/u^2 + sin(uT) F''/u^3 + ...
        osc = (-mp.sin(u * T) * F(T) / u - mp.cos(u * T) * mp.diff(F, T) / u ** 2
               + mp.sin(u * T) * mp.diff(F, T, 2) / u ** 3 + mp.cos(u * T) * mp.diff(F, T, 3) / u ** 4)
    else:
        osc = mp.quadosc(lambda t: mp.cos(u * t) * F(t), [T, mp.inf], omega=u)
    tail = 2 * float(smooth - 2 * math.sqrt(y) * osc) / d
    Nsm = T / (2 * PI) * math.log(T / (2 * PI * math.e)) + 7.0 / 8
    ST = g.size - Nsm                                # S(T+) at the last zero used
    bnd = -2 * float(w2(np.array([T]), d)[0]) / d * ST
    yi = int(round(y))                               # Landau: at a prime power y the mean of cos(gamma ln y) is
    if abs(y - yi) < 1e-12 and _LA[yi] > 0:          # -Lambda(y)/(2 pi sqrt y) per unit height, not 0
        tail += 2 * _LA[yi] / (PI * d * T)
    return head, tail, bnd


def hann_h(z):
    """Fourier transform of the unit-mass Hann window of length L at frequency w: e^{i w c} h(w L/2)."""
    z = np.asarray(z, dtype=float)
    den = z * (1 - (z / PI) ** 2)
    with np.errstate(divide='ignore', invalid='ignore'):
        v = np.sin(z) / den
    v = np.where(np.abs(z) < 1e-9, 1.0, v)
    v = np.where(np.abs(np.abs(z) - PI) < 1e-7, 0.5, v)
    return v


def avec(g, d):
    r = 0.5 + 1j * g
    return (np.exp(r * math.log(1 + d)) - 1) / r


def offdiag(g, deltas, L, centres, Z=100.0):
    """O(delta, c) = (1/delta) sum_{rho != rho'} a a'^* e^{i(g-g')c} h((g-g')L/2), all rho (both signs);
    pairs with |g - g'| L/2 <= Z.  Also the random-phase variance 8 sum_{g>g'} |b|^2 (same-sign pairs)."""
    cs = np.asarray(centres, dtype=float)
    A = [avec(g, d) for d in deltas]
    acc = np.zeros((len(deltas), cs.size)); var = np.zeros(len(deltas))
    wmax = 2 * Z / L
    m = 1
    while m < g.size:
        dw = g[m:] - g[:-m]
        msk = dw <= wmax
        if not msk.any():
            break
        idx = np.nonzero(msk)[0]
        dwm = dw[idx]; hh = hann_h(dwm * L / 2)
        E = np.exp(1j * np.outer(cs, dwm))
        for q, d in enumerate(deltas):
            b = A[q][idx + m] * np.conj(A[q][idx]) * hh / d
            acc[q] += 4 * (E @ b).real
            var[q] += 8 * float(np.sum(np.abs(b) ** 2))
        m += 1
    n0 = int(np.searchsorted(g, wmax))
    if n0 > 0:
        gs = g[:n0]
        sw = gs[:, None] + gs[None, :]
        hh = np.where(sw <= wmax, hann_h(sw * L / 2), 0.0)
        for q, d in enumerate(deltas):
            a0 = A[q][:n0]
            bb = a0[:, None] * a0[None, :] * hh / d
            for ic, c in enumerate(cs):
                acc[q, ic] += 2 * float(np.sum(bb * np.exp(1j * sw * c)).real)
    return acc, var


def hann(n):
    return 1 - np.cos(2 * PI * (np.arange(n) + 0.5) / n)


def e_window(ef, j0, n, d):
    x = np.exp(U0 + S * (j0 + np.arange(n)))
    w = hann(n)
    return float(np.sum(w * ef.e(d * x)) / w.sum())


def fix_pred(ef, H, a, b, step=LIN):
    """mean over x = a + i step (i >= 0, x + H <= ... , x < b) of D(H/x) + e(H); x = 0 excluded (D(inf) = c1 used)."""
    tot = 0.0; cnt = 0
    for lo in range(a, b, 2000000 * step):
        x = np.arange(lo, min(b, lo + 2000000 * step), step, dtype=float)
        if x[0] == 0:
            tot += C1 + float(Dvec(H / x[1:]).sum())
        else:
            tot += float(Dvec(H / x).sum())
        cnt += x.size
    return tot / cnt + float(ef.e(float(H)))


def phase_theory(scr):
    res = {}
    print('c1 = %.7f (0.0461914)   D(1) = %.6f (0.187597)   CMS = 1 - gamma - ln 2pi = %.6f' % (C1, Dfrak(1.0), CMS))
    res['c1'] = C1; res['D1'] = Dfrak(1.0); res['CMS'] = CMS
    g = load_zeros()
    print('zeros: %d, last %.4f' % (g.size, g[-1]))
    rows = []
    for d in [1.0, 0.5, 0.1, 1e-2, 1e-3]:
        head, tail, bnd = D_from_zeros(g, d)
        tot = head + tail + bnd
        rows.append(dict(delta=d, D=Dfrak(d), head=head, tail=tail, bnd=bnd, zeros_total=tot, diff=tot - Dfrak(d),
                         D_minus_ln=Dfrak(d) - math.log(1 / d), small_delta=CMS + 1.75 * d))
        print('delta %-6g D closed %.7f  zeros %.7f (head %.7f + smooth tail %.7f + S(T) term %+.2e)  diff %+.2e | D - ln(1/delta) = %.6f, CMS + 7 delta/4 = %.6f'
              % (d, Dfrak(d), tot, head, tail, bnd, tot - Dfrak(d), Dfrak(d) - math.log(1 / d), CMS + 1.75 * d))
    res['D_zero_check'] = rows
    # sieve-side smooth law and its distance to D
    for d in [1e-3, 1e-2, 0.1]:
        hl = math.log(1 / d) - EG - math.log(2 * PI) + (1 + d) / d * math.log(1 + d)
        print('delta %g: additive HL law %.6f, D %.6f, D - HL = %.6f (7 delta/4 = %.6f)' % (d, hl, Dfrak(d), Dfrak(d) - hl, 1.75 * d))
    # e(H)
    ef = Efun()
    Hs = [0.5, 1, 1.5, 2, 3, 4, 6, 8, 12, 16, 30, 64, 100, 300, 1000, 3000, 1e4, 1e5, 1e6, 2e6]
    res['e'] = {}
    for H in Hs:
        ev = float(ef.e(H)); fv = float(ef.f(H))
        res['e'][str(H)] = dict(f=fv, e=ev)
        print('H %-8g f(H) %+.6f  e(H) %+.6f   -1/(pi^2 H)-type scale: e*H = %+.4f' % (H, fv, ev, ev * H))
    # running maximum of |e| beyond H
    hh = np.arange(1, NS + 1, dtype=float); ee = ef.e(hh)
    for a in [10, 100, 1000, 10 ** 4, 10 ** 5, 10 ** 6]:
        print('max |e(H)| for integer H in [%d, %d]: %.2e ; mean e: %+.2e' % (a, min(10 * a, NS), np.abs(ee[a - 1:10 * a]).max(), ee[a - 1:10 * a].mean()))
    # dictionary
    print('dictionary: weight x^a dx on [0, X], fixed H: V/H - ln(X/H) -> CMS - 1/(a+1); a = 0: %.6f; [X,2X]: CMS + 2 ln 2 - 1 = %.6f; local: %.6f'
          % (CMS - 1, CMS + 2 * math.log(2) - 1, CMS))
    # cell predictions (proportional)
    pred = {}
    for (nm, j0, n, Lw) in windows():
        for d in DNOM:
            if not cell_ok(nm, j0, n, d):
                continue
            dd = dk(d)
            u = math.log(1 / dd) / (2 * PI * Lw)
            pred['%s|%g' % (nm, d)] = dict(delta=dd, D=Dfrak(dd), e=e_window(ef, j0, n, dd), u=u, Lw=Lw,
                                           seG=Dfrak(dd) * math.sqrt(2 * dd / Lw))
    res['prop_pred'] = pred
    for d in DNOM:
        dd = dk(d)
        print('delta_k %.8g: D = %.6f ; <e> dyadic k=0..13: %s' % (dd, Dfrak(dd), ' '.join('%+.4f' % pred['dy%02d|%g' % (k, d)]['e'] for k in range(14) if 'dy%02d|%g' % (k, d) in pred)))
    for nm in ['x16_0', 'x16_1', 'x16_2', 'long']:
        print(nm, ' '.join('%g: u %.3f e %+.5f' % (d, pred['%s|%g' % (nm, d)]['u'], pred['%s|%g' % (nm, d)]['e']) for d in DNOM if '%s|%g' % (nm, d) in pred))
    # fixed-H predictions
    fp = {}
    for (nm, a, b) in FIXWIN:
        for H in HFIX:
            p = fix_pred(ef, H, a, b - H if b + H > XMAX else b)
            Xr = b if a == 0 else a
            fp['%s|%d' % (nm, H)] = dict(pred=p, minus_ln=p - math.log(Xr / H))
            print('fixed H %-8d window %-10s pred V/H %.5f ; minus ln(X/H) (X = %g): %+.5f' % (H, nm, p, Xr, p - math.log(Xr / H)))
    res['fix_pred'] = fp
    # small-H predictions (mean ln x over the range computed in closed form)
    a, b = SMALL_LO, SMALL_HI
    mln = (b * math.log(b) - b - a * math.log(a) + a) / (b - a)
    sp = {}
    for H in HSMALL:
        p = mln - 1 + float(ef.f(H))
        asym = mln - math.log(H) + CMS
        sp[str(H)] = dict(pred=p, asym=asym, e=float(ef.e(H)))
        print('small H %-5d pred V/H = <ln x> - 1 + f(H) = %.5f ; asymptotic law %.5f ; e(H) %+.5f' % (H, p, asym, p - asym))
    res['small_pred'] = sp; res['small_mean_ln'] = mln
    json.dump(res, open(os.path.join(OUT, 'r219_theory.json'), 'w'), indent=1)


def phase_zeros(scr):
    g = load_zeros()
    res = {}
    ds = [dk(d) for d in (1e-3, 1e-2, 1e-1, 1.0)]
    lab = ['0.001', '0.01', '0.1', '1']
    for (nm, L, cent) in [('dyadic', math.log(2), [U0 + (k + 0.5) * math.log(2) for k in range(14)]),
                          ('x16', 4 * math.log(2), [U0 + (4 * k + 2) * math.log(2) for k in range(3)]),
                          ('long', windows()[-1][3], [U0 + windows()[-1][3] / 2])]:
        t0 = time.time()
        acc, var = offdiag(g, ds, L, cent)
        acc2, var2 = offdiag(g[:20000], ds, L, cent)
        res[nm] = dict(L=L, centres=cent, O40={l: acc[i].tolist() for i, l in enumerate(lab)},
                       O20={l: acc2[i].tolist() for i, l in enumerate(lab)},
                       sd_rand40={l: math.sqrt(var[i]) for i, l in enumerate(lab)},
                       sd_rand20={l: math.sqrt(var2[i]) for i, l in enumerate(lab)})
        for i, l in enumerate(lab):
            o = acc[i]; o2 = acc2[i]
            u = math.log(1 / ds[i]) / (2 * PI * L)
            print('%-6s delta %s (u = %.2f): O from 40,000 zeros: mean %+.5f, sd over windows %.5f, n %d ; random-phase sd %.5f ; Gaussian D sqrt(2 delta/L) %.5f ; max |O40 - O20| %.5f'
                  % (nm, l, u, o.mean(), o.std(ddof=1) if o.size > 1 else float('nan'), o.size, math.sqrt(var[i]),
                     Dfrak(ds[i]) * math.sqrt(2 * ds[i] / L), np.abs(o - o2).max()))
            print('        values: ' + ' '.join('%+.4f' % v for v in o))
        print('  (%.1f s)' % (time.time() - t0))
    json.dump(res, open(os.path.join(OUT, 'r219_zero.json'), 'w'), indent=1)


def phase_sieve(scr):
    """one pass to XMAX: psi on the geometric grid, Lambda-sums in cells ((c)1000, (c+1)1000], small-H sums."""
    xg = np.exp(U0 + S * np.arange(NG + 1))
    base = small_primes(int(XMAX ** 0.5) + 1)
    odd = base[1:]
    # prime powers p^k, k >= 2
    pw = []; lg = []
    for p in base:
        q = int(p) * int(p)
        while q <= XMAX:
            pw.append(q); lg.append(math.log(p)); q *= int(p)
    o = np.argsort(pw); pw = np.array(pw, dtype=np.int64)[o]; lg = np.array(lg)[o]
    theta = np.zeros(NG + 1)
    lin = np.zeros(XMAX // LIN, dtype=np.float32)
    ssum = {H: [] for H in HSMALL}; scnt = {H: [] for H in HSMALL}
    carry = np.zeros(0)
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
            pr = np.concatenate(([2], pr[1:]))
        lp = np.log(pr.astype(np.float64))
        cs = run + np.cumsum(lp)
        j0 = np.searchsorted(xg, lo, 'left'); j1 = np.searchsorted(xg, hi, 'left')
        idx = np.searchsorted(pr, xg[j0:j1], 'right')
        theta[j0:j1] = np.where(idx > 0, cs[np.maximum(idx - 1, 0)], run)
        c0 = lo // LIN
        lin[c0:c0 + (hi - lo) // LIN] = np.bincount((pr - 1) // LIN - c0, weights=lp, minlength=(hi - lo) // LIN)
        if lo < 10 ** 6 <= hi:
            th6 = float(cs[np.searchsorted(pr, 10 ** 6, 'right') - 1])
        if lo < 10 ** 9 <= hi:
            pi9 = cnt + int(np.searchsorted(pr, 10 ** 9, 'right'))
        if SMALL_LO <= lo < SMALL_HI:
            lam = np.zeros(hi - lo)                      # index i <-> n = lo + 1 + i
            lam[pr - lo - 1] = lp
            m = (pw > lo) & (pw <= hi)
            lam[pw[m] - lo - 1] += lg[m]
            for a in range(0, hi - lo, CH):
                full = np.concatenate((carry, lam[a:a + CH]))
                cc = np.concatenate(([0.0], np.cumsum(full)))
                for H in HSMALL:
                    v = cc[H:] - cc[:-H] - H
                    ssum[H].append(float(np.dot(v, v))); scnt[H].append(int(v.size))
                carry = full[-(max(HSMALL) - 1):]
        run = float(cs[-1]); cnt += pr.size
        lo = hi
    cl = np.concatenate(([0.0], np.cumsum(lg)))
    psi = theta + cl[np.searchsorted(pw, xg, 'right')]
    psi6 = th6 + cl[np.searchsorted(pw, 10 ** 6, 'right')]
    np.add.at(lin, (pw - 1) // LIN, lg.astype(np.float32))
    np.save(os.path.join(scr, 'psi_grid.npy'), psi)
    np.save(os.path.join(scr, 'lin.npy'), lin)
    json.dump(dict(pi_1e9=pi9, psi_1e6=psi6, theta_1e6=th6, XMAX=XMAX, pi_XMAX=cnt,
                   small_sum={str(H): ssum[H] for H in HSMALL}, small_cnt={str(H): scnt[H] for H in HSMALL}),
              open(os.path.join(scr, 'sieve_out.json'), 'w'))
    print('code checks: pi(1e9) = %d (must be 50847534); psi(1e6) = %.6f (must be 999586.597); pi(3e10) = %d (1300005926)' % (pi9, psi6, cnt))


def phase_primes(scr):
    th = json.load(open(os.path.join(OUT, 'r219_theory.json')))
    zz = json.load(open(os.path.join(OUT, 'r219_zero.json')))
    so = json.load(open(os.path.join(scr, 'sieve_out.json')))
    res = dict(checks=dict(pi_1e9=so['pi_1e9'], psi_1e6=so['psi_1e6'], pi_XMAX=so['pi_XMAX']))
    ok = {}
    ok['R0'] = (so['pi_1e9'] == 50847534 and abs(so['psi_1e6'] - 999586.597) < 1e-3 and abs(th['D1'] - 0.187597) < 1e-6
                and abs(th['c1'] - 0.0461914) < 1e-7
                and all(abs(r['diff']) < 1e-5 for r in th['D_zero_check'] if r['delta'] in (0.5, 0.1, 0.01)))
    print('R0 code checks:', 'PASS' if ok['R0'] else 'FAIL')
    # ---------- proportional cells
    psi = np.load(os.path.join(scr, 'psi_grid.npy'))
    xg = np.exp(U0 + S * np.arange(NG + 1))
    zlab = {1e-3: '0.001', 1e-2: '0.01', 1e-1: '0.1', 1.0: '1'}
    zfam = {'dy': 'dyadic', 'x1': 'x16', 'lo': 'long'}
    zidx = lambda nm: int(nm[2:]) if nm.startswith('dy') else (int(nm[4:]) if nm.startswith('x16') else 0)
    cells = {}
    for (nm, j0, n, Lw) in windows():
        w = hann(n)
        for d in DNOM:
            if not cell_ok(nm, j0, n, d):
                continue
            k = KSH[d]; dd = dk(d)
            x = xg[j0:j0 + n]
            De = psi[j0 + k:j0 + n + k] - psi[j0:j0 + n] - dd * x
            M = float(np.sum(w * De * De / (dd * x)) / w.sum())
            pr = th['prop_pred']['%s|%g' % (nm, d)]
            fam = zfam[nm[:2]]
            if d >= 1e-2:
                se = zz[fam]['sd_rand40'][zlab[d]]
            else:
                se = pr['seG']
            c = dict(delta=dd, M=M, D=pr['D'], e=pr['e'], r=M - pr['D'] - pr['e'], u=pr['u'], Lw=Lw, se=se)
            if d >= 1e-3:
                c['O40'] = zz[fam]['O40'][zlab[d]][zidx(nm)]
                c['rz'] = c['r'] - c['O40']
            cells['%s|%g' % (nm, d)] = c
    res['prop'] = cells
    print('\nproportional intervals: r = M - D(delta) - <e(delta x)>   (Hann mean over ln x)')
    print('dyadic windows [1e6 2^k, 1e6 2^(k+1)], k = 0..13:')
    groups = []; ok2 = True; okb = True
    for d in DNOM:
        rs = np.array([cells['dy%02d|%g' % (k, d)]['r'] for k in range(14) if 'dy%02d|%g' % (k, d) in cells])
        c0 = cells['dy00|%g' % d]
        m = float(rs.mean()); sd = float(rs.std(ddof=1)); sem = sd / math.sqrt(rs.size)
        p2 = abs(m) <= 3.5 * sem + 0.003
        ok2 &= p2
        if d <= 1e-3:
            okb &= m >= -0.5
        groups.append(dict(fam='dyadic', d=d, u=c0['u'], m=m, se=c0['se'] / math.sqrt(rs.size), sem_emp=sem, n=int(rs.size)))
        print(' delta %-6g u %.2f D %.4f | r: %s' % (d, c0['u'], c0['D'], ' '.join('%+.3f' % v for v in rs)))
        print('     mean r %+.5f  sd %.4f (registered per-window SE %.4f)  SE of mean %.4f  t = %+.2f  -> R2 %s' % (m, sd, c0['se'], sem, m / sem, 'pass' if p2 else 'FAIL'))
    ok['R2'] = bool(ok2 and okb)
    for d in DNOM:
        ks = [k for k in range(3) if 'x16_%d|%g' % (k, d) in cells]
        rs = np.array([cells['x16_%d|%g' % (k, d)]['r'] for k in ks]); c0 = cells['x16_0|%g' % d]
        groups.append(dict(fam='x16', d=d, u=c0['u'], m=float(rs.mean()), se=c0['se'] / math.sqrt(rs.size), n=int(rs.size)))
        print(' [X,16X] delta %-6g u %.2f | r: %s  (SE per window %.4f)' % (d, c0['u'], ' '.join('%+.4f' % v for v in rs), c0['se']))
    for d in DNOM:
        c0 = cells['long|%g' % d]
        groups.append(dict(fam='long', d=d, u=c0['u'], m=c0['r'], se=c0['se'], n=1))
        print(' [1e6,1e10] delta %-6g u %.3f | M %.5f D %.5f e %+.5f r %+.5f (SE %.4f)' % (d, c0['u'], c0['M'], c0['D'], c0['e'], c0['r'], c0['se']))
    res['groups'] = groups
    # R3: single cells
    zs = np.array([c['r'] / (4 * c['se'] + 0.003) for c in cells.values()])
    z6 = np.array([abs(c['r']) / (6 * c['se'] + 0.003) for c in cells.values()])
    n4 = int(np.sum(np.abs(zs) > 1)); n6 = int(np.sum(z6 > 1))
    ok['R3'] = n4 <= 2 and n6 == 0
    res['R3'] = dict(cells=len(cells), beyond4=n4, beyond6=n6, worst=float(np.abs(zs).max()))
    print('R3: %d cells, %d beyond 4 SE + 0.003 (allowed 2), %d beyond 6 SE + 0.003 (allowed 0); worst |r|/(4 SE + 0.003) = %.2f -> %s'
          % (len(cells), n4, n6, np.abs(zs).max(), 'PASS' if ok['R3'] else 'FAIL'))
    # R4: no dependence on u (18 group means, 16 distinct u)
    uu = np.array([g['u'] for g in groups]); mm = np.array([g['m'] for g in groups]); ww = 1 / np.array([g['se'] for g in groups]) ** 2
    ub = np.sum(ww * uu) / ww.sum(); b = float(np.sum(ww * (uu - ub) * mm) / np.sum(ww * (uu - ub) ** 2)); seb = float(1 / math.sqrt(np.sum(ww * (uu - ub) ** 2)))
    a0 = float(np.sum(ww * mm) / ww.sum()); sea = float(1 / math.sqrt(ww.sum()))
    ok['R4'] = abs(b) <= 4 * seb + 0.01 and seb <= 0.08 and abs(a0) <= 4 * sea + 0.003
    res['R4'] = dict(slope=b, se_slope=seb, mean=a0, se_mean=sea, distinct_u=int(len(set(round(float(v), 6) for v in uu))))
    print('R4: weighted fit of the %d group means on u (%d distinct u): slope %+.4f +- %.4f, weighted mean %+.5f +- %.5f -> %s'
          % (len(groups), res['R4']['distinct_u'], b, seb, a0, sea, 'PASS' if ok['R4'] else 'FAIL'))
    print('    alternative (b) "correction -> -1 for u >> 1": dyadic means at u >= 1.59 must be >= -0.5: %s' % ('yes' if okb else 'NO'))
    # R5: zero side
    tolz = {1e-3: 0.03, 1e-2: 0.003, 1e-1: 0.001, 1.0: 0.001}
    ok5 = True; res['R5'] = {}
    for d in (1e-3, 1e-2, 1e-1, 1.0):
        v = np.array([abs(c['rz']) for key, c in cells.items() if key.endswith('|%g' % d)])
        p5 = bool(v.max() <= tolz[d]); ok5 &= p5
        res['R5']['%g' % d] = dict(max=float(v.max()), rms=float(np.sqrt(np.mean(v ** 2))), tol=tolz[d], n=int(v.size))
        print('R5 delta %-6g: max |M - D - <e> - O_zeros| over %d cells = %.5f (rms %.5f), tolerance %.3f -> %s' % (d, v.size, v.max(), np.sqrt(np.mean(v ** 2)), tolz[d], 'pass' if p5 else 'FAIL'))
    ok['R5'] = ok5
    del psi
    # ---------- fixed H
    lin = np.load(os.path.join(scr, 'lin.npy'))
    cum = np.concatenate(([0.0], np.cumsum(lin, dtype=np.float64))); del lin
    print('\nfixed H, uniform dx, x = multiples of 1000:   psi(3e10) = %.3f' % cum[-1])
    ok1 = True; res['fix'] = {}
    for (nm, a, b) in FIXWIN:
        for H in HFIX:
            h = H // LIN; i0 = a // LIN; i1 = b // LIN
            v = (cum[i0 + h:i1 + h] - cum[i0:i1] - H) ** 2 / H
            V = float(v.mean())
            blk = v[:(v.size // 16) * 16].reshape(16, -1).mean(axis=1)
            seb_ = float(blk.std(ddof=1) / 4)
            rho2 = 1 + 2 * float(np.sum((1 - np.arange(1, h) / h) ** 2))
            pred = th['fix_pred']['%s|%d' % (nm, H)]['pred']
            seG = pred * math.sqrt(2 * rho2 * LIN / (b - a))
            Xr = b if a == 0 else a
            p1 = abs(V - pred) <= 4 * seG + 0.005
            if not nm.startswith('chk'):
                ok1 &= p1
            res['fix']['%s|%d' % (nm, H)] = dict(V=V, pred=pred, seG=seG, se_block=seb_, minus_ln=V - math.log(Xr / H), pred_minus_ln=pred - math.log(Xr / H))
            print(' H %-8d window %-10s V/H %.5f  pred %.5f  diff %+.5f  SE %.5f (16 blocks: %.5f) | V/H - ln(X/H) = %+.4f (pred %+.4f; candidates: [0,X] %.4f, local %.4f, [X,2X] %.4f) %s'
                  % (H, nm, V, pred, V - pred, seG, seb_, V - math.log(Xr / H), pred - math.log(Xr / H), CMS - 1, CMS, CMS + 2 * math.log(2) - 1, 'pass' if p1 else 'FAIL'))
    ok['R1'] = bool(ok1)
    del cum
    # ---------- small H
    print('\nsmall fixed H on n in (%d, %d]: V/H against <ln x> - 1 + f(H)' % (SMALL_LO, SMALL_HI))
    ok6 = True; res['small'] = {}
    for H in HSMALL:
        sm = np.array(so['small_sum'][str(H)]); cn = np.array(so['small_cnt'][str(H)])
        V = float(sm.sum() / cn.sum() / H)
        bm = sm / cn / H
        se = float(bm.std(ddof=1) / math.sqrt(bm.size))
        sp = th['small_pred'][str(H)]
        p6 = abs(V - sp['pred']) <= 4 * se + 0.005
        if H in (1, 3):
            p6 = p6 and abs(V - sp['asym']) >= 0.2
        ok6 &= p6
        res['small'][str(H)] = dict(block0_sum=float(sm[0]), block0_cnt=int(cn[0]), V=V, pred=sp['pred'], asym=sp['asym'], se=se, e_meas=V - sp['asym'], e_pred=sp['e'])
        print(' H %-5d V/H %.5f  pred %.5f  diff %+.5f  SE(48 blocks) %.5f | e measured %+.5f, e predicted %+.5f %s'
              % (H, V, sp['pred'], V - sp['pred'], se, V - sp['asym'], sp['e'], 'pass' if p6 else 'FAIL'))
    ok['R6'] = bool(ok6)
    res['rules'] = {k: bool(v) for k, v in ok.items()}
    print()
    for k in sorted(ok):
        print(k, 'PASS' if ok[k] else 'FAIL')
    json.dump(res, open(os.path.join(OUT, 'r219_primes.json'), 'w'), indent=1)
    if not all(ok.values()):
        sys.exit(1)


if __name__ == '__main__':
    if len(sys.argv) != 3 or sys.argv[1] not in ('theory', 'zeros', 'sieve', 'primes'):
        print(__doc__); print('usage: r219.py <theory|zeros|sieve|primes> <scratch dir>'); sys.exit(2)
    t0 = time.time()
    globals()['phase_' + sys.argv[1]](sys.argv[2])
    print('phase %s done in %.1f s' % (sys.argv[1], time.time() - t0))
