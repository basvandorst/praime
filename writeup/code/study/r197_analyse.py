"""Round 197 analysis (preregister/round197.txt): all statistics from the saved counts (r197_counts.json) and zeros
(r197_zeros.json). Writes OUT/r197.json. usage: r197.py analyse  (or python3 r197_analyse.py)"""
import os, sys, json, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r197 as R
import r197_hl as HL

OUT, SCR, X, KMAX, QMOD, QTW = R.OUT, R.SCR, R.X, R.KMAX, R.QMOD, R.QTW
NG = KMAX + 1                       # grid points x_k, k = 0..52


def load_counts():
    fn = os.path.join(OUT, 'r197_counts.json')
    if not os.path.exists(fn):
        fn = os.path.join(SCR, 'r197_counts.json')
    d = json.load(open(fn))
    cnt = np.array([d['windows'][str(k)]['count420'] for k in range(KMAX)], dtype=np.int64)
    lsum = np.array([d['windows'][str(k)]['lnsum420'] for k in range(KMAX)])
    tw = np.array([d['windows'][str(k)]['twin2310'] for k in range(KMAX)], dtype=np.int64)
    return cnt, lsum, tw


def prime_powers():
    """sum of Lambda over the prime powers p^j, j >= 2, below KMAX X, per window and class mod 420."""
    pp = np.zeros((KMAX, QMOD))
    lim = KMAX * X
    for p in HL.small_primes(math.isqrt(lim) + 1):
        p = int(p); v = p * p
        while v < lim:
            pp[v // X, v % QMOD] += math.log(p); v *= p
    return pp


def psi_grid(lsum, pp):
    """psi(x_k; 420, a), k = 0..52 (x_0 = 0)."""
    g = np.zeros((NG, QMOD))
    g[1:] = np.cumsum(lsum + pp, axis=0)
    return g


def E_series(psi):
    """E_chi(x_k) for every character (complex arrays over k) and E(x_k) = psi(x_k) - x_k for zeta."""
    out = {'zeta': psi.sum(1) - X * np.arange(NG, dtype=np.float64)}
    a = np.arange(QMOD)
    for q, lab, kappa, tab in R.chars_all():
        out[lab] = psi @ tab[a % q]
    return out


def wk(K):
    return np.array([1.0 / k for k in range(1, K + 1)])


def S1(E, a):
    """point echo: sum_k w_k Re[E(a x_k) conj E(x_k)]/x_k / sum w_k, k = 1..floor(52/a)."""
    K = (NG - 1) // a
    k = np.arange(1, K + 1)
    v = (E[a * k] * np.conj(E[k])).real / (k * X)
    w = wk(K)
    return float((w * v).sum() / w.sum()), v


def S2(E, a):
    """increment echo and the two variances; k = 1..floor(52/a)-1."""
    K = (NG - 1) // a - 1
    k = np.arange(1, K + 1)
    dA = E[k + 1] - E[k]; dB = E[a * (k + 1)] - E[a * k]
    w = wk(K)
    c = (dB * np.conj(dA)).real / (k * X); vA = np.abs(dA) ** 2 / (k * X); vB = np.abs(dB) ** 2 / (k * X)
    C = float((w * c).sum() / w.sum()); VA = float((w * vA).sum() / w.sum()); VB = float((w * vB).sum() / w.sum())
    return C, VA, VB, C / math.sqrt(VA * VB), c


def load_zeros():
    fn = os.path.join(OUT, 'r197_zeros.json')
    if not os.path.exists(fn):
        fn = os.path.join(SCR, 'r197_zeros.json')
    Z = json.load(open(fn))
    zz = np.loadtxt(os.path.join(HERE, '..', '..', 'data', 'riemann', 'zeros_40000_flint.txt'))
    Z['zeta'] = {'gammas': np.concatenate([-zz[::-1], zz]).tolist(), 'H': float(zz[-1]), 'H_merged': float(zz[-1]), 'real': True}
    return Z


def explicit(lab, Z, cst, xs, H):
    """truncated explicit formula at the points xs: -sum_{|gamma|<=H} x^rho/rho + A_chi(x) (x > 1)."""
    g = np.array(Z[lab]['gammas']); g = g[np.abs(g) <= H]
    rho = 0.5 + 1j * g
    xs = np.asarray(xs, dtype=np.float64)
    out = np.zeros(len(xs), dtype=complex)
    lx = np.log(xs)
    for i, x in enumerate(xs):
        if x <= 1:
            continue
        out[i] = -np.sum(np.exp(rho * lx[i]) / rho)
        if lab == 'zeta':
            out[i] += -math.log(2 * math.pi) - 0.5 * math.log(1 - x ** -2)
        else:
            q, tab, LpL1, b, kappa = cst[lab]
            if kappa == 1:
                out[i] += -b + math.atanh(1 / x)
            else:
                out[i] += -math.log(x) - 1 * 0 - b - 0.5 * math.log(1 - x ** -2)
    return out


def class_dev(counts):
    """Poisson-normalised deviations per row: (n - mean)/sqrt(mean), rows = windows."""
    m = counts.mean(1, keepdims=True)
    return (counts - m) / np.sqrt(m), m[:, 0]


def pair_stats(U, V, w=None):
    """per-pair class-aligned products g_k = (1/n) sum_c U_k(c) V_k(c); mean (weights w), se from the scatter."""
    g = (U * V).mean(1)
    if w is None:
        w = np.ones(len(g))
    mean = float((w * g).sum() / w.sum())
    neff = w.sum() ** 2 / (w ** 2).sum()
    se = float(np.sqrt((w * (g - mean) ** 2).sum() / w.sum() / max(neff - 1, 1)))
    return mean, se, g


def hl_setup(kind, Q, lags, ratio_pairs, verbose=True):
    """prefix sums F at all breakpoints needed for lag pairs, ratio pairs and the within-window triangle."""
    n = X // Q
    jobs = {}
    br, val = HL.triangle_breaks(n); jobs['within'] = (br, val)
    for l in lags:
        br, val = HL.trapezoid_breaks(l * X // Q, n, n); jobs['lag%d' % l] = (br, val)
    for a, k in ratio_pairs:
        br, val = HL.trapezoid_breaks((a - 1) * k * X // Q, n, a * X // Q); jobs['ratio%d_%d' % (a, k)] = (br, val)
    allb = sorted(set(b for br, _ in jobs.values() for b in br))
    F = HL.stream(kind, Q, max(allb), allb, verbose=verbose)
    F[0] = (0.0, 0.0); F[-1] = (0.0, 0.0)
    return {name: val(F) for name, (br, val) in jobs.items()}, n


def density(kind, Q, x):
    """expected count per class point at x: primes (Q/phi(Q))/ln x; twins c_Q/(ln x ln(x+2)) as r42.predict."""
    qf = [int(p) for p in HL.PR[HL.PR < 50] if Q % p == 0]
    if kind == 'prime':
        phi = Q
        for p in qf:
            phi = phi // p * (p - 1)
        return (Q / phi) / math.log(x)
    P = HL.PR[HL.PR > max(qf)].astype(np.float64)
    P = P[P < 2e7]
    c = math.prod(1 / (1 - 1 / p) ** 2 for p in qf) * math.exp(float(np.sum(np.log((1 - 2 / P) / (1 - 1 / P) ** 2))))
    return c / (math.log(x) * math.log(x + 2))


def main():
    cnt, lsum, tw = load_counts()
    pp = prime_powers()
    psi = psi_grid(lsum, pp)
    cst = R.all_consts()
    Es = E_series(psi)
    Z = load_zeros()
    res = {'grid': 'x_k = k 1e9, k = 0..52', 'pi_5.2e10': int(cnt.sum()), 'twins_5.2e10': int(tw.sum()),
           'psi_check': {'psi(1e9)': float(psi[1].sum()), 'psi(1e10)': float(psi[10].sum()), 'psi(5e10)': float(psi[50].sum())},
           'echo': {}, 'classes': {}}
    xs = X * np.arange(NG, dtype=np.float64)
    print('pi(5.2e10) = %d, twins below 5.2e10 = %d, psi(1e10) - 1e10 = %.1f' % (cnt.sum(), tw.sum(), psi[10].sum() - 1e10))
    # ---------------- S1, S2 per character with P1 (closed form) and P2 (explicit formula at the same points)
    print('\n== echo per character: measured | P2 explicit formula (H=1000; H=300) | P1 asymptotic J')
    for lab in Es:
        E = Es[lab]; J = R.Jfun(lab, cst[lab])
        Hm = Z[lab]['H_merged'] if lab != 'zeta' else None
        Hs = (float(Hm), 1000.0 if Hm > 1000 else 300.0) if lab != 'zeta' else (float(Z['zeta']['H']), 1000.0)
        EH = {H: explicit(lab, Z, cst, xs, H) for H in Hs}
        rmsfit = float(np.sqrt(np.mean(np.abs(E[1:] - EH[Hs[0]][1:]) ** 2 / xs[1:])))
        r = {'C_closed': J(1).real, 'rms_(E - E_H)/sqrt(x)': rmsfit,
             'rms_E/sqrt(x)': float(np.sqrt(np.mean(np.abs(E[1:]) ** 2 / xs[1:])))}
        line = '%-6s fit rms(E-E_H)/sqrt x = %.4f (rms E/sqrt x %.4f)' % (lab, rmsfit, r['rms_E/sqrt(x)'])
        for a in (2, 3, 4, 5):
            A, _ = S1(E, a); C, VA, VB, rc, _ = S2(E, a)
            A2 = {H: S1(EH[H], a)[0] for H in Hs}; C2 = {H: S2(EH[H], a)[0] for H in Hs}
            K = (NG - 1) // a - 1; w = wk(K)
            P1c = float(sum(w[k - 1] * R.c_inc(J, a, 1 / k) * k for k in range(1, K + 1)) / w.sum())
            P1v = float(sum(w[k - 1] * R.v_inc(J, 1 / k) * k for k in range(1, K + 1)) / w.sum())
            q = cst[lab][0] if cst[lab] else 1
            tail = 2 * math.sqrt(a) * math.log(q * Hs[0] / (2 * math.pi)) / (math.pi * Hs[0])
            errA = 3 * abs(A2[Hs[0]] - A2[Hs[1]]) + tail; errC = 3 * abs(C2[Hs[0]] - C2[Hs[1]]) + tail
            r['a%d' % a] = {'A_meas': A, 'A_P2': A2[Hs[0]], 'A_P2_lowH': A2[Hs[1]], 'A_P1_J': J(a).real, 'A_err': errA,
                            'A_pass': bool(abs(A - A2[Hs[0]]) <= errA),
                            'C_meas': C, 'C_P2': C2[Hs[0]], 'C_P2_lowH': C2[Hs[1]], 'C_P1': P1c, 'C_err': errC,
                            'C_pass': bool(abs(C - C2[Hs[0]]) <= errC), 'VA_meas': VA, 'VB_meas': VB, 'VA_P1': P1v,
                            'VB_P1': a * P1v, 'r_meas': rc, 'r_P1': P1c / math.sqrt(a) / P1v,
                            'kink': float(-(cst[lab][1][a % q].real if cst[lab] else 1.0) * R.LAM[a]) if a < len(R.LAM) else 0.0}
            if a in (2, 3):
                line += '\n   a=%d  A: %+.4f | %+.4f (%+.4f) | %+.4f %s   C/X: %+.4f | %+.4f (%+.4f) | %+.4f %s  r: %+.3f (P1 %+.3f)' % (
                    a, A, A2[Hs[0]], A2[Hs[1]], J(a).real, 'ok' if r['a%d' % a]['A_pass'] else 'FAIL',
                    C, C2[Hs[0]], C2[Hs[1]], P1c, 'ok' if r['a%d' % a]['C_pass'] else 'FAIL', rc, r['a%d' % a]['r_P1'])
        res['echo'][lab] = r
        print(line, flush=True)
    # ---------------- S3: class-aligned statistics
    c210 = cnt[:, :210] + cnt[:, 210:]
    units = [c for c in range(210) if math.gcd(c, 210) == 1]
    adm210 = [c for c in range(210) if math.gcd(c * (c + 2), 210) == 1]
    adm2310 = [c for c in range(QTW) if math.gcd(c * (c + 2), QTW) == 1]
    tw210 = np.zeros((KMAX, 210), dtype=np.int64)
    for c in range(QTW):
        tw210[:, c % 210] += tw[:, c]
    sets = {'prime210': ('prime', 210, c210[:, units], units),
            'twin210': ('twin', 210, tw210[:, adm210], adm210),
            'twin2310': ('twin', 2310, tw[:, adm2310], adm2310)}
    lags = list(range(1, 9)); ratio_pairs = [(2, k) for k in range(1, 26)] + [(3, k) for k in range(1, 17)]
    for name, (kind, Q, M, cls) in sets.items():
        print('\n== %s: %d classes' % (name, len(cls)), flush=True)
        hl, n = hl_setup(kind, Q, lags, ratio_pairs)
        U, m = class_dev(M[1:].astype(np.float64))                      # windows k = 1..51 -> rows 0..50
        xk = X * (np.arange(1, KMAX) + 0.5)
        rk = np.array([density(kind, Q, x) for x in xk])
        out = {'classes': len(cls), 'mean_count_per_class': m.tolist()}
        # within-window spread vs HL
        S = M[1:].var(1, ddof=1) / M[1:].mean(1)
        Spred = np.array([(n * r * (1 - r) + 2 * r * r * hl['within']) / (n * r) for r in rk])
        ratio = S / Spred
        out['within'] = {'ratio_per_window': ratio.tolist(), 'pooled_ratio': float(ratio.mean()),
                         'se_scatter': float(ratio.std(ddof=1) / math.sqrt(len(ratio))),
                         'se_nominal': math.sqrt(2 / (len(cls) - 1) / len(ratio)), 'S_meas': S.tolist(), 'S_pred': Spred.tolist()}
        print('  within-window spread / HL: pooled %.4f +- %.4f (scatter; nominal %.4f); first windows %s' % (
            ratio.mean(), out['within']['se_scatter'], out['within']['se_nominal'], np.round(ratio[:5], 3)))
        # lag pairs
        out['lag'] = {}
        for l in lags:
            A = U[:KMAX - 1 - l]; B = U[l:]
            mean, se, g = pair_stats(A, B)
            pred = np.sqrt(rk[:KMAX - 1 - l] * rk[l:]) * hl['lag%d' % l] / n
            out['lag'][l] = {'meas': mean, 'se': se, 'hl': float(pred.mean()), 'g_per_k': g.tolist(), 'hl_per_k': pred.tolist(),
                             'z': (mean - float(pred.mean())) / se}
            print('  lag %d: G = %+.5f +- %.5f   HL %+.5f   z = %+.2f' % (l, mean, se, pred.mean(), out['lag'][l]['z']))
        # ratio pairs
        out['ratio'] = {}
        for a in (2, 3):
            ks = [k for (aa, k) in ratio_pairs if aa == a]
            Ua = U[np.array(ks) - 1]
            MB = np.array([M[a * k: a * k + a].sum(0) for k in ks], dtype=np.float64)
            UB, mB = class_dev(MB)
            w = np.array([1 / k for k in ks])
            mean, se, g = pair_stats(Ua, UB, w)
            meanu, seu, _ = pair_stats(Ua, UB)
            pred = np.array([math.sqrt(rk[k - 1] * density(kind, Q, a * X * (k + 0.5))) * hl['ratio%d_%d' % (a, k)] / math.sqrt(n * (a * X // Q))
                             for k in ks])
            predw = float((w * pred).sum() / w.sum())
            out['ratio'][a] = {'meas_w': mean, 'se_w': se, 'meas_uniform': meanu, 'se_uniform': seu, 'hl_w': predw,
                               'hl_uniform': float(pred.mean()), 'g_per_k': g.tolist(), 'hl_per_k': pred.tolist(), 'z_w': (mean - predw) / se}
            print('  ratio %d: G = %+.5f +- %.5f (w=1/k; uniform %+.5f +- %.5f)   HL %+.5f (uniform %+.5f)   z = %+.2f' % (
                a, mean, se, meanu, seu, predw, pred.mean(), out['ratio'][a]['z_w']))
        res['classes'][name] = out
    # ---------------- S4: inheritance
    Up, mp_ = class_dev(c210[1:, units].astype(np.float64))
    idx = {c: i for i, c in enumerate(units)}
    s = np.array([[Up[k, idx[c]] + Up[k, idx[(c + 2) % 210]] for c in adm210] for k in range(KMAX - 1)])
    Ut, mt = class_dev(tw210[1:, adm210].astype(np.float64))
    beta = float((Ut * s).sum() / (s * s).sum())
    resid = Ut - beta * s
    se_b = float(math.sqrt(resid.var() * resid.size / (resid.size - 1) / (s * s).sum()))
    beta0 = float(np.sqrt((mt / mp_).mean()))
    # pure self-term: twin deviation on its own class only, and on the partner class only
    b_own = float((Ut * s_own).sum() / (s_own * s_own).sum()) if (s_own := np.array([[Up[k, idx[c]] for c in adm210] for k in range(KMAX - 1)])) is not None else 0
    b_partner = float((Ut * s_pa).sum() / (s_pa * s_pa).sum()) if (s_pa := np.array([[Up[k, idx[(c + 2) % 210]] for c in adm210] for k in range(KMAX - 1)])) is not None else 0
    inh = {'beta': beta, 'se': se_b, 'beta0': beta0, 'beta_own_class': b_own, 'beta_partner_class': b_partner,
           'corr_twin_vs_s': float(np.corrcoef(Ut.ravel(), s.ravel())[0, 1])}
    print('\n== inheritance: beta = %.4f +- %.4f (beta0 = %.4f; own class %.4f, partner %.4f; corr %.3f)' % (
        beta, se_b, beta0, b_own, b_partner, inh['corr_twin_vs_s']))
    # lag covariances of twin residuals (measured - HL) against prime (s) products, slope vs beta^2
    xs_, ys_ = [], []
    tl = res['classes']['twin210']['lag']
    for l in lags:
        gT = np.array(tl[l]['g_per_k']) - np.array(tl[l]['hl_per_k'])
        gP = (s[:KMAX - 1 - l] * s[l:]).mean(1)
        xs_.append(gP - gP.mean()); ys_.append(gT)
    xs_ = np.concatenate(xs_); ys_ = np.concatenate(ys_)
    slope = float((xs_ * ys_).sum() / (xs_ * xs_).sum())
    se_s = float(math.sqrt(((ys_ - slope * xs_) ** 2).mean() * len(xs_) / (len(xs_) - 1) / (xs_ * xs_).sum()))
    inh['lag_slope_twin_resid_on_prime_s'] = slope; inh['lag_slope_se'] = se_s; inh['beta_sq'] = beta ** 2
    inh['rms_prime_s_product'] = float(xs_.std()); inh['rms_twin_resid'] = float(ys_.std())
    print('   lag residuals: slope of twin residual on prime s-product = %.4f +- %.4f (beta^2 = %.4f); rms prime %.4f, twin %.4f' % (
        slope, se_s, beta ** 2, xs_.std(), ys_.std()))
    res['inheritance'] = inh
    json.dump(res, open(os.path.join(OUT, 'r197.json'), 'w'), indent=1)
    print('\nwritten', os.path.join(OUT, 'r197.json'))


if __name__ == '__main__':
    main()
