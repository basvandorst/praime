"""Round 205 (preregister/round205.txt): the entropy deficit (Kullback-Leibler divergence) of the primes among the
unit classes mod q in the window (x, (1+delta)x], against the closed form from D_chi(delta) of fact 2050.
Phase 'pred':    S_q(delta) = sum over chi != chi_0 mod q of D_{chi*}(delta) (chi* the primitive inducer), by
                 enumeration of the characters and by the closed form; targets of the registration.
Phase 'sieve':   one segmented pass to 1e9: sum of ln p per cell of a geometric grid (u_j = 1e6 r^j, r = 1 + 2e-4)
                 and per unit class mod 1680 (384 columns); the same with random classes (2 replicates, control);
                 sum of ln^2 p per cell; the prime powers p^k (k >= 2) as an explicit list. Saved to the scratch folder.
Phase 'analyse': statistics and rules -> writeup/data/study/r205.json.
Phase 'zeta':    exploratory two-cell position entropy for zeta (not registered) -> r205.json.
usage: python3 r205.py pred | sieve | analyse | zeta"""
import os, sys, json, math, cmath, time
import numpy as np

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'study')
SCR = '/home/bas/.claude/jobs/984f6317/tmp/r205'
GAMMA = 0.5772156649015329
T0 = 1e6; XEND = 1e9; LNR = math.log1p(2e-4); QM = 1680
J = int(math.floor(math.log(XEND / T0) / LNR))                    # cells j = 0..J-1: (u_j, u_{j+1}], u_J <= 1e9
QS = [3, 4, 5, 7, 8, 12, 15, 16, 24, 420]
DELTAS = [0.1, 0.5, 1.0, 2.0]
NBLOCK = 8
UNITS = [a for a in range(QM) if math.gcd(a, QM) == 1]
COL = np.full(QM, -1, dtype=np.int64)
for i, a in enumerate(UNITS):
    COL[a] = i


# ---------------------------------------------------------------- characters and predictions
def prime_factors(q):
    f = {}; p = 2
    while p * p <= q:
        while q % p == 0:
            f[p] = f.get(p, 0) + 1; q //= p
        p += 1
    if q > 1:
        f[q] = f.get(q, 0) + 1
    return f


def phi(q):
    r = q
    for p in prime_factors(q):
        r = r // p * (p - 1)
    return r


def characters(q):
    """all Dirichlet characters mod q as dicts unit -> complex, built from generators of each prime-power factor."""
    comps = []                                                   # list of (modulus, generator, order)
    for p, k in prime_factors(q).items():
        m = p ** k
        if p == 2:
            if k >= 2:
                comps.append((m, m - 1, 2))
            if k >= 3:
                comps.append((m, 5, 2 ** (k - 2)))
        else:
            o = (p - 1) * p ** (k - 1)
            g = next(g for g in range(2, m) if math.gcd(g, m) == 1 and all(pow(g, o // r, m) != 1 for r in prime_factors(o)))
            comps.append((m, g, o))
    # discrete logs of every unit in every component
    units = [a for a in range(q) if math.gcd(a, q) == 1]
    logs = {a: [] for a in units}
    k2 = prime_factors(q).get(2, 0)
    for (m, g, o) in comps:
        if m % 2 == 0 and g == m - 1:                             # sign component of (Z/2^k)*: a = (-1)^e 5^f
            for a in units:
                am = a % m
                e = 0 if (k2 == 2 and am == 1) or (k2 >= 3 and any(pow(5, f, m) == am for f in range(2 ** (k2 - 2)))) else 1
                logs[a].append(e)
        elif m % 2 == 0:
            tab = {}
            for f in range(o):
                tab[pow(5, f, m)] = f; tab[(m - pow(5, f, m)) % m] = f
            for a in units:
                logs[a].append(tab[a % m])
        else:
            tab = {pow(g, f, m): f for f in range(o)}
            for a in units:
                logs[a].append(tab[a % m])
    chars = []
    orders = [o for (_, _, o) in comps]
    idx = [0] * len(comps)
    while True:
        chars.append({a: cmath.exp(2j * math.pi * sum(i * l / o for i, l, o in zip(idx, logs[a], orders))) for a in units})
        t = len(idx) - 1
        while t >= 0:
            idx[t] += 1
            if idx[t] < orders[t]:
                break
            idx[t] = 0; t -= 1
        if t < 0:
            break
    return chars


def conductor(q, ch):
    for d in sorted(x for x in range(1, q + 1) if q % x == 0):
        if all(abs(ch[a] - 1) < 1e-9 for a in ch if a % d == 1 % d):
            return d


def inducer_value(q, ch, d, n):
    """chi*(n) for the primitive character mod d inducing ch (0 if gcd(n, d) > 1)."""
    if math.gcd(n, d) > 1:
        return 0.0
    m = n % d
    while math.gcd(m, q) > 1:
        m += d
    return ch[m % q]


def Lam(n):
    f = prime_factors(n)
    return math.log(next(iter(f))) if len(f) == 1 else 0.0


def Om(a, d):
    O0 = ((2 + d) / d) * math.log(1 + d / 2)
    return (2 * (1 + d) / d) * math.log(1 + d) - O0 if a else O0


def D_prim(cond, a, rechi, d):
    """D_chi(delta) of fact 2050 for a primitive character of conductor cond, parity a, rechi(n) = Re chi(n)."""
    v = math.log(cond / (2 * math.pi * d)) - GAMMA + Om(a, d)
    return v - 2 / d * sum(Lam(n) * rechi(n) * ((1 + d) / n - 1) for n in range(2, int(1 + d + 1e-12) + 1))


def S_enum(q, d):
    """sum over the non-principal characters mod q of D of the primitive inducer; also the count of real ones."""
    s = 0.0; nreal = 0
    for ch in characters(q):
        c = conductor(q, ch)
        if c == 1:
            continue
        a = 1 if abs(ch[q - 1] + 1) < 1e-9 else 0
        s += D_prim(c, a, lambda n: complex(inducer_value(q, ch, c, n)).real, d)
        nreal += all(abs(v.imag) < 1e-9 for v in ch.values())
    return s, nreal


def S_closed(q, d):
    """closed form: phi (ln q - sum_{p|q} ln p/(p-1)) - (phi-1)(ln(2 pi d) + gamma) + (phi/2 - 1) Om_0 + (phi/2) Om_1
    - (2/d) sum_{n <= 1+d} Lam(n)((1+d)/n - 1)(phi(q_n)[n = 1 mod q_n] - 1), q_n = q without the prime of n."""
    ph = phi(q)
    s = ph * (math.log(q) - sum(math.log(p) / (p - 1) for p in prime_factors(q)))
    s += -(ph - 1) * (math.log(2 * math.pi * d) + GAMMA) + (ph // 2 - 1) * Om(0, d) + (ph // 2) * Om(1, d)
    for n in range(2, int(1 + d + 1e-12) + 1):
        L = Lam(n)
        if L:
            p = next(iter(prime_factors(n))); qn = q
            while qn % p == 0:
                qn //= p
            s -= 2 / d * L * ((1 + d) / n - 1) * (phi(qn) * (1 if n % qn == 1 % qn else 0) - 1)
    return s


def kdelta(d):
    k = int(round(math.log1p(d) / LNR))
    return k, math.expm1(k * LNR)


def window_mean_invlog(d):
    """mean over ln x in [ln 1e6, ln u_{J-k}] of 1/(ln x + c_d), c_d = (1+d) ln(1+d)/d - 1."""
    k, dk = kdelta(d)
    a = math.log(T0); b = a + (J - k) * LNR; c = (1 + dk) * math.log1p(dk) / dk - 1
    return math.log((b + c) / (a + c)) / (b - a)


def pred():
    res = {}
    for q in QS:
        for d in DELTAS:
            k, dk = kdelta(d)
            s, nreal = S_enum(q, dk); s2 = S_closed(q, dk)
            assert abs(s - s2) < 1e-9, (q, d, s, s2)
            b = math.sqrt(1 + dk) - 1
            res['%d_%g' % (q, d)] = dict(q=q, delta=d, k=k, delta_k=dk, phi=phi(q), nreal=nreal, S=s, S_per_char=s / (phi(q) - 1),
                                         rho=s / (phi(q) - 1) * window_mean_invlog(d), bias=nreal * b * b / dk)
    return res


# ---------------------------------------------------------------- sieve
def base_primes(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0]


def sieve():
    os.makedirs(SCR, exist_ok=True)
    t0 = time.time()
    lo0 = int(T0); hi_all = int(T0 * math.exp(J * LNR))
    bp = base_primes(int(hi_all ** 0.5) + 1); bp_odd = bp[1:]
    A = np.zeros(J * 384); R = [np.zeros(J * 384) for _ in range(2)]; W2 = np.zeros(J); NP = np.zeros(J)
    rng = np.random.default_rng(205)
    SEG = 1 << 24                                                 # odd numbers per segment
    lo = lo0 + 1                                                  # first odd
    while lo <= hi_all:
        n = min(SEG, (hi_all - lo) // 2 + 1)
        s = np.ones(n, dtype=bool)
        hi = lo + 2 * (n - 1)
        for p in bp_odd:
            p = int(p)
            if p * p > hi:
                break
            st = max(p * p, ((lo + p - 1) // p) * p)
            if st % 2 == 0:
                st += p
            s[(st - lo) // 2::p] = False
        pr = lo + 2 * np.nonzero(s)[0].astype(np.int64)
        lp = np.log(pr.astype(np.float64))
        c = np.floor((lp - math.log(T0)) / LNR).astype(np.int64)
        ok = (c >= 0) & (c < J)
        pr = pr[ok]; lp = lp[ok]; c = c[ok]
        A += np.bincount(c * 384 + COL[pr % QM], weights=lp, minlength=J * 384)
        for r in R:
            r += np.bincount(c * 384 + rng.integers(0, 384, size=len(pr)), weights=lp, minlength=J * 384)
        W2 += np.bincount(c, weights=lp * lp, minlength=J); NP += np.bincount(c, minlength=J)
        lo = hi + 2
    pw = []                                                       # prime powers p^k, k >= 2, in (1e6, u_J]
    for p in bp:
        p = int(p); m = p * p
        while m <= hi_all:
            if m > lo0:
                pw.append((m, p))
            m *= p
    pw = np.array(sorted(pw), dtype=np.int64)
    np.savez(os.path.join(SCR, 'r205_cells.npz'), A=A.reshape(J, 384).astype(np.float64), R0=R[0].reshape(J, 384).astype(np.float32),
             R1=R[1].reshape(J, 384).astype(np.float32), W2=W2, NP=NP, pw=pw)
    print('sieve done: %d primes in (1e6, %d], %d prime powers, %.0f s' % (NP.sum(), hi_all, len(pw), time.time() - t0))


# ---------------------------------------------------------------- analysis
def fold(M, q):
    """fold the 384 columns (units mod 1680) to the phi(q) unit classes mod q."""
    uq = [a for a in range(q) if math.gcd(a, q) == 1]; pos = {a: i for i, a in enumerate(uq)}
    out = np.zeros((M.shape[0], len(uq)))
    for i, a in enumerate(UNITS):
        out[:, pos[a % q]] += M[:, i]
    return out, uq, pos


def stats(cells, w2, q, k, dk, x):
    """cells: J x phi increments of the weight per class; returns Q(x), KL-normalised, rho(x) on the windows j = 0..J-k."""
    ph = cells.shape[1]
    C = np.vstack([np.zeros((1, ph)), np.cumsum(cells, axis=0)])
    D = C[k:] - C[:-k]                                            # window sums per class
    tot = D.sum(axis=1)
    Qx = ph * ((D - tot[:, None] / ph) ** 2).sum(axis=1) / (dk * x)
    P = D / tot[:, None]
    with np.errstate(divide='ignore', invalid='ignore'):
        KLreg = np.where(P > 0, P * np.log(ph * P), 0.0).sum(axis=1)   # the registered evaluation (cancels when Q -> 0)
    e = ph * (D - tot[:, None] / ph) / tot[:, None]               # stable: K = (1/phi) sum [(1+e) log1p(e) - e]
    KL = ((1 + e) * np.log1p(e) - e).sum(axis=1) / ph
    stats.last = (KLreg, np.abs(e).max(axis=1))
    c2 = np.concatenate([[0.0], np.cumsum(w2)]); W2 = c2[k:] - c2[:-k]
    Ksamp = (ph - 1) * W2 / (2 * tot ** 2)
    return Qx, 2 * KL * tot ** 2 / (dk * x), KL / Ksamp, KL, Ksamp


def blockse(v):
    b = np.array([c.mean() for c in np.array_split(v, NBLOCK)])
    return float(v.mean()), float(b.std(ddof=1) / math.sqrt(NBLOCK)), [float(t) for t in b]


def analyse():
    z = np.load(os.path.join(SCR, 'r205_cells.npz'))
    A = z['A']; W2p = z['W2']; pw = z['pw']
    P = pred(); res = {'meta': dict(T0=T0, XEND=XEND, LNR=LNR, J=J, nprimes=float(z['NP'].sum()), npowers=int(len(pw)), nblock=NBLOCK), 'cells': {}}
    u = T0 * np.exp(LNR * np.arange(J + 1))
    pwc = np.floor((np.log(pw[:, 0].astype(float)) - math.log(T0)) / LNR).astype(np.int64)
    for q in QS:
        th, uq, pos = fold(A, q)                                  # theta weights (primes only)
        ps = th.copy(); w2 = W2p.copy()                           # psi weights: add the prime powers coprime to q
        for (m, p), c in zip(pw, pwc):
            if 0 <= c < J and math.gcd(int(m), q) == 1:
                ps[c, pos[int(m) % q]] += math.log(p); w2[c] += math.log(p) ** 2
        ctl = [fold(z[nm].astype(np.float64), q)[0] for nm in ('R0', 'R1')]
        for d in DELTAS:
            k, dk = kdelta(d); x = u[:J - k + 1]
            Qx, Kn, rho, KL, Ksamp = stats(ps, w2, q, k, dk, x); stats.last_psi = stats.last
            Kn_reg = Kn * stats.last[0] / np.where(KL > 0, KL, 1.0)
            Qt, Knt, rhot, _, _ = stats(th, W2p, q, k, dk, x)
            rc = [stats(c, W2p, q, k, dk, x)[2] for c in ctl]
            sub = x <= 1e7                                        # sub-window for the independent check
            pr = P['%d_%g' % (q, d)]
            mQ, seQ, bQ = blockse(Qx); mK, seK, _ = blockse(Kn); mr, ser, br = blockse(rho); mt, set_, _ = blockse(Qt)
            md, sed, _ = blockse(Qt - Qx)
            KLreg, emax = stats.last_psi
            good = Qx > 1e-6 * Qx.mean()                           # windows away from a zero crossing of the quadratic form
            tot_over = Kn / np.maximum(Qx, 1e-300)
            nf = phi(q)
            res['cells']['%d_%g' % (q, d)] = dict(pred=pr, n=int(len(x)), A=mQ, A_se=seQ, A_blocks=bQ, A_kl=mK, A_kl_se=seK,
                rho=mr, rho_se=ser, rho_blocks=br, rho_max_block=max(br), A_theta=mt, A_theta_se=set_, bias=md, bias_se=sed,
                ctl_rho=[float(c.mean()) for c in rc], A_sub=float(Qx[sub].mean()), A_kl_sub=float(Kn[sub].mean()), n_sub=int(sub.sum()),
                kl_over_quad_min=float(tot_over[good].min()), kl_over_quad_max=float(tot_over[good].max()), n_excluded=int((~good).sum()),
                kl_over_quad_min_reg=float((Kn_reg / Qx).min()), kl_over_quad_max_reg=float((Kn_reg / Qx).max()), emax=float(emax.max()),
                sandwich_ok=bool(np.all(tot_over[good] <= 2 + 1e-6) and np.all(tot_over[good] >= 1 / (nf - 1) - 1e-6)),
                taylor_ok=bool(np.all(np.abs(tot_over[good] - 1) <= emax[good] / 3 / (1 - emax[good]) + 1e-6)),
                KL_first=float(KL[0]), KL_last=float(KL[-1]), Ksamp_first=float(Ksamp[0]), Ksamp_last=float(Ksamp[-1]))
    res['rules'] = rules(res['cells'])
    json.dump(res, open(os.path.join(OUT, 'r205.json'), 'w'), indent=1, default=float)
    for k, v in res['rules'].items():
        print(k, v if not isinstance(v, dict) else {a: b for a, b in v.items() if a != 'fails'}, v.get('fails', '') if isinstance(v, dict) else '')
    return res


def rules(cells):
    R = {}
    dev = {k: c['A'] / c['pred']['S'] - 1 for k, c in cells.items()}
    f1 = [k for k, c in cells.items() if abs(dev[k]) > max(3 * c['A_se'] / c['pred']['S'], 0.10) or (c['pred']['q'] == 420 and abs(dev[k]) > 0.05)]
    R['R1'] = dict(passed=bool(not f1 and abs(np.mean(list(dev.values()))) <= 0.03), fails=f1, max_abs_dev=max(abs(v) for v in dev.values()),
                   mean_dev=float(np.mean(list(dev.values()))), max_abs_dev_420=max(abs(dev[k]) for k in dev if k.startswith('420_')))
    f2 = [k for k, c in cells.items() if c['rho_max_block'] >= 1 or abs(c['rho'] / c['pred']['rho'] - 1) > max(3 * c['rho_se'] / c['pred']['rho'], 0.12)]
    R['R2'] = dict(passed=not f2, fails=f2, max_block=max(c['rho_max_block'] for c in cells.values()),
                   max_abs_dev=max(abs(c['rho'] / c['pred']['rho'] - 1) for c in cells.values()))
    k3 = ['%d_%g' % (q, d) for q in (8, 12, 15, 16, 24, 420) for d in (1.0, 2.0)]
    r3 = {k: cells[k]['bias'] / cells[k]['pred']['bias'] for k in k3}
    R['R3'] = dict(passed=all(0.5 <= v <= 1.5 for v in r3.values()), fails=[k for k, v in r3.items() if not 0.5 <= v <= 1.5], ratios=r3)
    f4 = [k for k, c in cells.items() if not (0.9 <= c['kl_over_quad_min_reg'] and c['kl_over_quad_max_reg'] <= 1.1) or abs(c['A_kl'] / c['A'] - 1) > 0.01]
    f4s = [k for k, c in cells.items() if not (0.9 <= c['kl_over_quad_min'] and c['kl_over_quad_max'] <= 1.1) or abs(c['A_kl'] / c['A'] - 1) > 0.01]
    R['R4'] = dict(passed=not f4, fails=f4, passed_stable_posthoc=not f4s, fails_stable=f4s, max_mean_dev=max(abs(c['A_kl'] / c['A'] - 1) for c in cells.values()),
                   sandwich_all=all(c['sandwich_ok'] for c in cells.values()), taylor_all=all(c['taylor_ok'] for c in cells.values()),
                   excluded_windows=sum(c['n_excluded'] for c in cells.values()))
    fc = []; allc = []
    for k, c in cells.items():
        p = c['pred']; neff = (c['n'] - 1) * LNR / math.log1p(p['delta_k']); tol = 4 * math.sqrt(2 / ((p['phi'] - 1) * neff))
        allc += c['ctl_rho']
        if any(abs(v - 1) > tol for v in c['ctl_rho']):
            fc.append(k)
    R['C1'] = dict(passed=bool(not fc and abs(np.mean(allc) - 1) <= 0.10), fails=fc, mean=float(np.mean(allc)))
    return R


def zeta_position():
    """exploratory (not registered): the two-cell position entropy of the primes, cells (x, r x], (r x, r^2 x], r = 1 + delta_k
    (delta = 1): KL of the Lambda-masses from the lengths, against the zero sum
    C_Z = sum_rho |(r^rho - 1)(r^rho - r)/rho|^2 / (2 r (1+r)^2 delta^2) (RH, simple zeros), and against sampling noise."""
    import sympy
    z = np.load(os.path.join(SCR, 'r205_cells.npz')); pw = z['pw']
    cells = z['A'].sum(axis=1); w2 = z['W2'].copy()
    pwc = np.floor((np.log(pw[:, 0].astype(float)) - math.log(T0)) / LNR).astype(np.int64)
    for (m, p), c in zip(pw, pwc):
        if 0 <= c < J:
            cells[c] += math.log(p); w2[c] += math.log(p) ** 2
    C = np.concatenate([[0.0], np.cumsum(cells)]); C2 = np.concatenate([[0.0], np.cumsum(w2)])
    k, dk = kdelta(1.0); r = 1 + dk
    n = J - 2 * k + 1; x = T0 * np.exp(LNR * np.arange(n))
    M1 = C[k:k + n] - C[:n]; M2 = C[2 * k:2 * k + n] - C[k:k + n]; W2 = C2[2 * k:2 * k + n] - C2[:n]
    P1 = M1 / (M1 + M2); U1 = 1 / (1 + r)
    e1 = P1 / U1 - 1; e2 = (1 - P1) / (1 - U1) - 1
    KL = U1 * ((1 + e1) * np.log1p(e1) - e1) + (1 - U1) * ((1 + e2) * np.log1p(e2) - e2)
    f = r * (M1 - dk * x) - (M2 - dk * r * x)
    quad = f ** 2 / (2 * r * (1 + r) ** 2 * dk ** 2 * x ** 2)
    Ksamp = W2 / (2 * (M1 + M2) ** 2)
    g = np.loadtxt(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'riemann', 'zeros_40000_flint.txt'))
    g = np.ravel(g) if g.ndim == 1 else g[:, -1]
    rho = 0.5 + 1j * g
    terms = np.abs((r ** rho - 1) * (r ** rho - r) / rho) ** 2
    CZ = 2 * terms.sum() / (2 * r * (1 + r) ** 2 * dk ** 2)          # both signs of the ordinate
    m, se, b = blockse(x * KL); mq, _, _ = blockse(x * quad); mr, ser, br = blockse(KL / Ksamp)
    return dict(delta_k=dk, n=int(n), xKL=m, xKL_se=se, xKL_blocks=b, xquad=mq, C_Z=float(CZ), zeros=int(len(g)), rho=mr, rho_se=ser, rho_max_block=max(br),
                KL_first=float(KL[0]), KL_last=float(KL[-1]))


if __name__ == '__main__':
    ph = sys.argv[1] if len(sys.argv) > 1 else 'pred'
    if ph == 'pred':
        P = pred()
        json.dump(P, open(os.path.join(OUT, 'r205_pred.json'), 'w'), indent=1)
        print('S_q(delta) [per character] | rho target | bias target (n_real b^2/delta)')
        for q in QS:
            print('q=%4d phi=%3d nreal=%2d ' % (q, phi(q), P['%d_0.1' % q]['nreal']) + ' '.join('%8.4f[%6.4f]' % (P['%d_%g' % (q, d)]['S'], P['%d_%g' % (q, d)]['S_per_char']) for d in DELTAS))
            print('      rho: ' + ' '.join('%7.4f' % P['%d_%g' % (q, d)]['rho'] for d in DELTAS) + '   bias: ' + ' '.join('%7.4f' % P['%d_%g' % (q, d)]['bias'] for d in DELTAS))
    elif ph == 'sieve':
        sieve()
    elif ph == 'analyse':
        analyse()
    elif ph == 'zeta':
        r = json.load(open(os.path.join(OUT, 'r205.json'))); r['zeta_position'] = zeta_position()
        json.dump(r, open(os.path.join(OUT, 'r205.json'), 'w'), indent=1, default=float); print({a: b for a, b in r['zeta_position'].items() if a != 'xKL_blocks'})
