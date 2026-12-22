"""Closure with the cross term for round 147's 0.94 (follow-up of DEEPEN_094.md).

Two candidate cross terms, both tested against the per-bin DATA - SURR differences of phasebin_094.py:
  A  composed dilations: the other primes' waves are evaluated on p's dilated coordinate.  First order:
     s_data = s_base / (1 + d_p + S'),  s_surr = s_base / ((1 + d_p)(1 + S'))  (S' = sum of the other waves' densities - 1),
     so inside a p-bin of density rho = 1 + d_p the other waves' modulation is amplified by 1/rho in the data:
     Var_data - Var_surr = Var(S') (1/rho^2) (1/rho^2 - 1)  > 0 in the dip.  Tested by simulation (CUE base + waves).
  B  local level: the base's spacing variance depends on L (the zeros are more rigid than GUE by a term falling in L);
     inside p's bin the other primes' structure is measured against the local density rho L/2pi, so the base behaves as a
     spectrum at L_loc = rho L:  Var_data(bin) - Var_surr(bin) = [V(rho L) - V(L)] / rho^2, with V(L) the level curve of
     the base.  V(L) is taken (i) from the real zeros themselves (all L-functions of the five sets, binned in L; the mix
     of good and bad primes is the same in every L-bin) and (ii) from level_out.txt (exact two-point function, formal).
Usage: closure_094.py level | table | simA [nmat] [p] | simA2 [nmat] [p] [primes]"""
import os, sys, math, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import phasebin_094 as pb
LZ = pb.LZ; SETS = pb.SETS
LEVEL_TABLE = [(8.0, 0.15614), (8.3, 0.15703), (9.4, 0.15993), (10.2, 0.16173), (10.7, 0.16274), (11.0, 0.16331),
               (11.2, 0.16367), (24.47, 0.17485)]      # lowzero/spacing/level_out.txt, zeta column Var(s)

def load_all():
    Z = {}
    for name, (files, lo, hi) in SETS.items():
        for f in files:
            z = np.load(LZ + f)
            for k in z.files:
                D = int(k[1:]); g = np.sort(np.array(z[k])); t = g[(g >= lo) & (g <= hi)]
                if len(t) > 3: Z.setdefault(D, []).append(t)
    return Z

def level_empirical(edges=np.arange(8.8, 11.81, 0.4)):
    """Var(s) of the real zeros as a function of L = ln(q t / 2 pi), all L-functions of all sets; errors by jackknife over D."""
    Z = load_all(); rows = []
    for D, parts in Z.items():
        for t in parts:
            q = abs(D); x = pb.unfold(t, q); s = np.diff(x); tm = 0.5 * (t[1:] + t[:-1]); L = np.log(q * tm / (2 * math.pi))
            rows.append((D, L, s))
    nb = len(edges) - 1; keys = list(range(len(rows)))
    acc = np.zeros((len(rows), nb, 3))
    for i, (D, L, s) in enumerate(rows):
        b = np.clip(((L - edges[0]) / (edges[1] - edges[0])).astype(int), -1, nb)
        for j in range(nb):
            m = b == j; acc[i, j] = (m.sum(), s[m].sum(), (s[m] ** 2).sum())
    tot = acc.sum(0); V = tot[:, 2] / tot[:, 0] - (tot[:, 1] / tot[:, 0]) ** 2
    # jackknife over L-functions
    jk = []
    for i in range(len(rows)):
        t_ = tot - acc[i]; jk.append(t_[:, 2] / t_[:, 0] - (t_[:, 1] / t_[:, 0]) ** 2)
    jk = np.array(jk); se = np.sqrt((len(rows) - 1) / len(rows) * ((jk - jk.mean(0)) ** 2).sum(0))
    mid = 0.5 * (edges[1:] + edges[:-1])
    print('empirical level: Var(s) of the real zeros per L-bin (all five sets, %d L-function pieces, %d spacings)' % (len(rows), int(tot[:, 0].sum())))
    for j in range(nb): print('   L in [%.1f,%.1f)  n %6d  Var %.5f +- %.5f   level_out %.5f' % (edges[j], edges[j + 1], tot[j, 0], V[j], se[j], np.interp(mid[j], *zip(*LEVEL_TABLE))))
    w = 1 / se ** 2; A = np.vstack([np.ones(nb), mid]).T
    cov = np.linalg.inv(A.T @ (A * w[:, None])); beta = cov @ (A.T @ (w * V))
    chi2 = (w * (V - A @ beta) ** 2).sum()
    print('   weighted fit V = a + b L: a %.4f  b %.5f +- %.5f per unit L  (chi2 %.1f / %d)' % (beta[0], beta[1], math.sqrt(cov[1, 1]), chi2, nb - 2))
    tabslope = (np.interp(11.0, *zip(*LEVEL_TABLE)) - np.interp(9.4, *zip(*LEVEL_TABLE))) / 1.6
    print('   level_out slope between L = 9.4 and 11.0: %.5f per unit L' % tabslope)
    json.dump(dict(edges=edges.tolist(), V=V.tolist(), se=se.tolist(), n=tot[:, 0].tolist(), a=beta[0], b=beta[1], b_se=math.sqrt(cov[1, 1]), tabslope=tabslope),
              open(os.path.join(HERE, 'closure_094_level.json'), 'w'))
    return beta[1], tabslope

def perbin(name, p, nb=8, nph=4):
    """DATA - SURR per bin with jackknife errors over L-functions (same arms as phasebin_094, same seed)."""
    files, lo, hi = SETS[name]; Z = {}
    for f in files:
        z = np.load(LZ + f); Z.update({int(k[1:]): np.sort(np.array(z[k])) for k in z.files})
    rng = np.random.default_rng(94)
    new = lambda: {k: np.zeros(nb) for k in ('n', 's1', 's2', 'r1', 'r2', 'rho')}
    Dd, Ds, Ld = [], [], []
    for D, g in Z.items():
        q = abs(D); t = g[(g >= lo) & (g <= hi)]; c = pb.kron(D, p)
        if c != 0:
            a = new(); pb.accumulate(a, pb.unfold(t, q), t, q, p, 0.0 if c == 1 else math.pi, nb); Dd.append(a)
            tm = 0.5 * (t[1:] + t[:-1]); Ld.append(np.log(q * tm / (2 * math.pi)))
        else:
            off = rng.uniform(0, 2 * math.pi); a = new()
            for j in range(nph):
                ph = off + 2 * math.pi * j / nph
                x, th = pb.add_wave(t, q, p, ph); pb.accumulate(a, x, th, q, p, ph, nb)
            Ds.append(a)
    def stats(lst):
        T = {k: sum(a[k] for a in lst) for k in lst[0]}
        return T['s2'] / T['n'] - (T['s1'] / T['n']) ** 2, T['s1'] / T['n'], T['rho'] / T['n']
    vd, msd, rhod = stats(Dd); vs, mss, rhos = stats(Ds)
    # jackknife over L-functions in each arm (independent arms)
    def jk(lst):
        T = {k: sum(a[k] for a in lst) for k in lst[0]}; out = []
        for a in lst:
            n = T['n'] - a['n']; s1 = T['s1'] - a['s1']; s2 = T['s2'] - a['s2']; out.append(s2 / n - (s1 / n) ** 2)
        out = np.array(out); m = len(lst); return np.sqrt((m - 1) / m * ((out - out.mean(0)) ** 2).sum(0))
    se = np.sqrt(jk(Dd) ** 2 + jk(Ds) ** 2)
    return dict(vd=vd, vs=vs, diff=vd - vs, se=se, rho=rhos, ms=mss, L=float(np.concatenate(Ld).mean()), nd=len(Dd), ns=len(Ds))

def table(b_emp, b_tab):
    print('\nper-bin DATA - SURR (real zeros) against the closures.  B_emp: local level with the empirical slope; B_tab: with level_out.')
    print('old closure predicts 0 in every bin; A (composed dilations) predicts > 0 in the dip (see simA).')
    res = {}
    for name, p in (('B', 2), ('B', 3), ('B', 5), ('Dn', 2), ('C', 3)):
        r = perbin(name, p); rho = r['rho']; L = r['L']
        predE = b_emp * (rho - 1) * L / rho ** 2; predT = b_tab * (rho - 1) * L / rho ** 2
        print('set %s p %d  (L %.2f, %d/%d L-functions)' % (name, p, L, r['nd'], r['ns']))
        print('   bin  <rho>   measured diff (se)    B_emp     B_tab')
        for j in range(len(rho)):
            print('   %2d  %.4f   %+.5f (%.5f)   %+.5f   %+.5f' % (j, rho[j], r['diff'][j], r['se'][j], predE[j], predT[j]))
        dip = [0, 7]; crest = [3, 4]
        md = np.average(r['diff'][dip], weights=1 / r['se'][dip] ** 2); sd = 1 / math.sqrt((1 / r['se'][dip] ** 2).sum())
        mc = np.average(r['diff'][crest], weights=1 / r['se'][crest] ** 2); sc = 1 / math.sqrt((1 / r['se'][crest] ** 2).sum())
        # chi2 of each closure over all bins (the two arms are independent; bins nearly so)
        c0 = ((r['diff'] / r['se']) ** 2).sum(); cE = (((r['diff'] - predE) / r['se']) ** 2).sum(); cT = (((r['diff'] - predT) / r['se']) ** 2).sum()
        # best scale of the B_emp shape
        k = (r['diff'] * predE / r['se'] ** 2).sum() / (predE ** 2 / r['se'] ** 2).sum(); kse = 1 / math.sqrt((predE ** 2 / r['se'] ** 2).sum())
        print('   dip  %+.5f (%.5f)  B_emp %+.5f  B_tab %+.5f | crest %+.5f (%.5f)  B_emp %+.5f  B_tab %+.5f' %
              (md, sd, predE[dip].mean(), predT[dip].mean(), mc, sc, predE[crest].mean(), predT[crest].mean()))
        print('   chi2 over 8 bins: old %.1f  B_emp %.1f  B_tab %.1f ; best scale of B_emp %.2f +- %.2f' % (c0, cE, cT, k, kse))
        res['%s_p%d' % (name, p)] = dict(L=L, rho=rho.tolist(), diff=r['diff'].tolist(), se=r['se'].tolist(), predE=predE.tolist(), predT=predT.tolist(),
                                         dip=[md, sd], crest=[mc, sc], chi2=[c0, cE, cT], scale=[k, kse])
    json.dump(res, open(os.path.join(HERE, 'closure_094_table.json'), 'w'))

def simA(nmat=120, N=400, q=850, t0=100.0, p=2, primes=(2, 3, 5, 7, 11, 13), nb=8, nph=4, seed=7):
    """Model A: CUE(N) base dilated by the full multi-prime wave (random signs), DATA arm with p present, SURR arm with
    p absent then re-mapped by p's wave (the closure).  Same estimator as phasebin_094."""
    rng = np.random.default_rng(seed); x0 = pb.unfold(np.array([t0]), q)[0]
    def cue():
        Zm = (rng.standard_normal((N, N)) + 1j * rng.standard_normal((N, N))) / math.sqrt(2); Q, R = np.linalg.qr(Zm)
        ang = np.sort(np.angle(np.linalg.eigvals(Q * (np.diag(R) / np.abs(np.diag(R)))[None, :])) % (2 * math.pi))
        return ang * N / (2 * math.pi) + x0
    def multi(y, signs):
        """x + sum_p' dN_p'(t(x)) = y"""
        x = y.copy(); tt = pb.tinv(y, q, np.full(len(y), t0 + 1.0))
        for _ in range(80):
            tt = pb.tinv(x, q, tt); xn = y - sum(pb.wave(tt, pp, 1, 0.0 if sg == 1 else math.pi) for pp, sg in signs.items())
            if np.max(abs(xn - x)) < 1e-11: x = xn; break
            x = xn
        return x, pb.tinv(x, q, tt)
    new = lambda: {k: np.zeros(nb) for k in ('n', 's1', 's2', 'r1', 'r2', 'rho')}
    Dd, Ds = [], []
    for it in range(nmat):
        y = cue(); signs = {pp: int(rng.choice([-1, 1])) for pp in primes}
        a = new(); x, th = multi(y, signs); pb.accumulate(a, x, th, q, p, 0.0 if signs[p] == 1 else math.pi, nb); Dd.append(a)
        y = cue(); signs = {pp: int(rng.choice([-1, 1])) for pp in primes if pp != p}
        xm, thm = multi(y, signs); a = new(); off = rng.uniform(0, 2 * math.pi)
        for j in range(nph):
            ph = off + 2 * math.pi * j / nph; x, th = pb.add_wave(thm, q, p, ph); pb.accumulate(a, x, th, q, p, ph, nb)
        Ds.append(a)
    def stats(lst):
        T = {k: sum(a[k] for a in lst) for k in lst[0]}
        n = T['n']; v = T['s2'] / n - (T['s1'] / n) ** 2; return v, T['rho'] / n, (n * v).sum() / n.sum()
    def jk(lst):
        T = {k: sum(a[k] for a in lst) for k in lst[0]}; out = []
        for a in lst:
            n = T['n'] - a['n']; s1 = T['s1'] - a['s1']; s2 = T['s2'] - a['s2']; out.append(s2 / n - (s1 / n) ** 2)
        out = np.array(out); m = len(lst); return np.sqrt((m - 1) / m * ((out - out.mean(0)) ** 2).sum(0))
    vd, rhod, wd = stats(Dd); vs, rhos, ws = stats(Ds); se = np.sqrt(jk(Dd) ** 2 + jk(Ds) ** 2)
    L = math.log(q * (t0 + 120) / (2 * math.pi))
    print('model A simulation: CUE(%d) x %d per arm, q %d, t from %.0f (L about %.2f), primes %s, p = %d' % (N, nmat, q, t0, L, primes, p))
    print('   bin  <rho>   var DATA   var SURR   diff (se)    excess ratio (data/surr)')
    for j in range(nb):
        print('   %2d  %.4f   %.5f   %.5f   %+.5f (%.5f)   %.3f' % (j, rhos[j], vd[j], vs[j], vd[j] - vs[j], se[j], (vd[j] - wd) / (vs[j] - ws) if abs(vs[j] - ws) > 1e-3 else float('nan')))
    # first-order prediction of A: Var(S') (1/rho^2)(1/rho^2 - 1), Var(S') from the waves' densities on the SURR arm's heights
    tt = np.linspace(t0, t0 + 250, 20001); L_ = np.log(q * tt / (2 * math.pi))
    varS = 0.0
    for pp in primes:
        if pp == p: continue
        k = 2 * math.pi * math.log(pp) / L_; z = pp ** -0.5 * np.exp(1j * tt * math.log(pp)); d = -(k / math.pi) * np.real(z / (1 - z))
        varS += np.var(d)
    print('   first order: Var(S\') = %.4f -> predicted dip diff %+.5f, crest diff %+.5f' % (varS, varS * (1 / rhos[0] ** 2) * (1 / rhos[0] ** 2 - 1), varS * (1 / rhos[3] ** 2) * (1 / rhos[3] ** 2 - 1)))
    json.dump(dict(rho=rhos.tolist(), vd=vd.tolist(), vs=vs.tolist(), se=se.tolist(), varS=varS, L=L), open(os.path.join(HERE, 'closure_094_simA_p%d.json' % p), 'w'))

def simA_paired(nmat=60, N=400, q=850, t0=100.0, p=2, primes=(2, 3, 5, 7, 11, 13), nb=8, seed=11):
    """Model A, paired: the same CUE base, the same signs and the same p-phase in both arms, so the per-bin difference is
    the cross term alone (the base noise cancels).  DATA: all waves at once; SURR: p removed, then p re-added by the closure."""
    rng = np.random.default_rng(seed); x0 = pb.unfold(np.array([t0]), q)[0]
    def cue():
        Zm = (rng.standard_normal((N, N)) + 1j * rng.standard_normal((N, N))) / math.sqrt(2); Q, R = np.linalg.qr(Zm)
        ang = np.sort(np.angle(np.linalg.eigvals(Q * (np.diag(R) / np.abs(np.diag(R)))[None, :])) % (2 * math.pi))
        return ang * N / (2 * math.pi) + x0
    def multi(y, signs):
        x = y.copy(); tt = pb.tinv(y, q, np.full(len(y), t0 + 1.0))
        for _ in range(80):
            tt = pb.tinv(x, q, tt); xn = y - sum(pb.wave(tt, pp, 1, 0.0 if sg == 1 else math.pi) for pp, sg in signs.items())
            if np.max(abs(xn - x)) < 1e-11: x = xn; break
            x = xn
        return x, pb.tinv(x, q, tt)
    new = lambda: {k: np.zeros(nb) for k in ('n', 's1', 's2', 'r1', 'r2', 'rho')}
    Dd, Ds = [], []
    for it in range(nmat):
        y = cue(); signs = {pp: int(rng.choice([-1, 1])) for pp in primes}; ph = 0.0 if signs[p] == 1 else math.pi
        a = new(); x, th = multi(y, signs); pb.accumulate(a, x, th, q, p, ph, nb); Dd.append(a)
        xm, thm = multi(y, {pp: sg for pp, sg in signs.items() if pp != p}); a = new()
        x, th = pb.add_wave(thm, q, p, ph); pb.accumulate(a, x, th, q, p, ph, nb); Ds.append(a)
    T = {k: sum(a[k] for a in Dd) for k in Dd[0]}; S = {k: sum(a[k] for a in Ds) for k in Ds[0]}
    vd = T['s2'] / T['n'] - (T['s1'] / T['n']) ** 2; vs = S['s2'] / S['n'] - (S['s1'] / S['n']) ** 2; rho = S['rho'] / S['n']
    per = np.array([(a['s2'] / a['n'] - (a['s1'] / a['n']) ** 2) - (b['s2'] / b['n'] - (b['s1'] / b['n']) ** 2) for a, b in zip(Dd, Ds)])
    se = per.std(0, ddof=1) / math.sqrt(nmat)
    print('model A paired simulation: CUE(%d) x %d, primes %s, p = %d (L about %.2f)' % (N, nmat, primes, p, math.log(q * (t0 + 120) / (2 * math.pi))))
    print('   bin  <rho>   var DATA   var SURR   diff (se)')
    for j in range(nb): print('   %2d  %.4f   %.5f   %.5f   %+.5f (%.5f)' % (j, rho[j], vd[j], vs[j], vd[j] - vs[j], se[j]))
    json.dump(dict(rho=rho.tolist(), vd=vd.tolist(), vs=vs.tolist(), se=se.tolist()), open(os.path.join(HERE, 'closure_094_simA_paired_p%d_%s.json' % (p, '_'.join(map(str, primes)))), 'w'))

if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'all'
    if cmd in ('level', 'all'): b_emp, b_tab = level_empirical()
    if cmd == 'table':
        d = json.load(open(os.path.join(HERE, 'closure_094_level.json'))); b_emp, b_tab = d['b'], d['tabslope']
    if cmd in ('table', 'all'): table(b_emp, b_tab)
    if cmd == 'simA': simA(int(sys.argv[2]) if len(sys.argv) > 2 else 120, p=int(sys.argv[3]) if len(sys.argv) > 3 else 2)
    if cmd == 'simA2':
        pr = tuple(int(v) for v in sys.argv[4].split(',')) if len(sys.argv) > 4 else (2, 3, 5, 7, 11, 13)
        simA_paired(int(sys.argv[2]) if len(sys.argv) > 2 else 60, p=int(sys.argv[3]) if len(sys.argv) > 3 else 2, primes=pr)
