#!/usr/bin/env python3
"""Round 220, independent check. Own methods throughout:
  A. a_p by point counting (table of squares mod p) for p < 2e4, against the given lists and PARI ellap
  B. the completed L-function by its exponentially convergent series (incomplete gamma, mpmath, own a_n):
     root number, first zeros, and c_1(f) = 2 Lambda'/Lambda at the analytic point s = 1
  C. c_1(f) by the numerical Hadamard sum (zeros + density tail); the zero sum of H_delta against the
     closed form coded a second time (trivial-zero series summed term by term, own Lam_f)
  D. Monte Carlo of the random-phase model against the analytic variance used for the tolerances
  E. (mode post) psi_f at grid points by a direct sum over own a_p; own estimator of D_f, the second
     differences and the cross terms from the grid file, against r220_primes.json; the rules recomputed
Usage: r220_check.py <pre|zero|post> <scratch dir>
  pre: A-D (no prime statistic; 5 minutes, B is slow); zero: A and C only; post: A, C and E
Ends in PASS/FAIL lines; exit code 1 on any failure.
"""
import sys, os, json, math
import numpy as np
import mpmath as mp
import functools
print = functools.partial(print, flush=True)

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', '..', 'data', 'study')
EG = 0.5772156649015329
# y^2 + y = x^3 + a2 x^2 + a4 x + a6  ->  (2y+1)^2 = 4x^3 + 4 a2 x^2 + 4 a4 x + 4 a6 + 1
CUR = {'11a': dict(a2=-1, a4=-10, a6=-20, N=11, eps=1, rank=0, z1=6.36261389, ap=[-2, -1, 1, -2, 1, 4]),
       '37a': dict(a2=0, a4=-1, a6=0, N=37, eps=-1, rank=1, z1=5.00317001, ap=[-2, -3, -2, -1, -5, -2])}
PMAX = 20000
fails = []


def check(name, cond, info=''):
    print(f'[{"PASS" if cond else "FAIL"}] {name} {info}')
    if not cond:
        fails.append(name)


def primes_to(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0]


def count_ap(c, p):
    """a_p = p + 1 - #E(F_p) (all projective solutions, singular point included at a bad prime)."""
    if p == 2:
        cnt = 1
        for x in range(2):
            for y in range(2):
                if (y * y + y - (x ** 3 + c['a2'] * x * x + c['a4'] * x + c['a6'])) % 2 == 0:
                    cnt += 1
        return p + 1 - cnt
    x = np.arange(p, dtype=np.int64)
    f = (4 * (x * x % p * x % p) + 4 * c['a2'] * (x * x % p) + 4 * c['a4'] * x + 4 * c['a6'] + 1) % p
    nsq = np.zeros(p, dtype=np.int64)             # number of z with z^2 = v
    np.add.at(nsq, x * x % p, 1)
    return int(p - np.sum(nsq[f]))                # p + 1 - (1 + sum_x #{z: z^2 = f(x)})


def an_table(c, ap, nmax):
    """arithmetic a_n, n <= nmax, from a_p (Hecke relations; bad prime: a_{p^k} = a_p^k)."""
    a = [0, 1] + [None] * (nmax - 1)
    for n in range(2, nmax + 1):
        m = n; p = next(q for q in range(2, n + 1) if n % q == 0)
        pk = 1
        while m % p == 0:
            m //= p; pk *= p
        if m > 1:
            a[n] = a[m] * a[pk]
        elif pk == p:
            a[n] = ap[p]
        else:
            a[n] = ap[p] * a[pk // p] - (0 if c['N'] % p == 0 else p * a[pk // p // p])
    return a


def Lam_ar(c, a, s):
    """N^(s/2) (2 pi)^-s Gamma(s) L(E, s), arithmetic normalisation (centre s = 1)."""
    rN = mp.sqrt(c['N']); tot = mp.mpf(0)
    for n in range(1, len(a)):
        if a[n]:
            xx = 2 * mp.pi * n / rN
            tot += a[n] * (xx ** (-s) * mp.gammainc(s, xx) + c['eps'] * xx ** (s - 2) * mp.gammainc(2 - s, xx))
    return tot


def lam_f(c, ap, nmax):
    """Lam_f(n), analytic normalisation, n <= nmax (own recurrence through alpha^k + beta^k)."""
    out = {}
    for p in [int(q) for q in primes_to(nmax)]:
        t = ap[p] / math.sqrt(p)
        if c['N'] % p == 0:
            sk = [2, t] + [t ** k for k in range(2, 40)]
        else:
            sk = [2.0, t]
            for k in range(2, 40):
                sk.append(t * sk[-1] - sk[-2])
        q, k = p, 1
        while q <= nmax:
            out[q] = sk[k] * math.log(p); q *= p; k += 1
    return out


def K_closed2(c, lam, d):
    """delta D_f(delta) coded again: (2+delta) c1-free form; trivial-zero series term by term."""
    y = 1 + d
    T = sum(y ** (-k - 0.5) / ((k + 0.5) * (k + 1.5)) for k in range(0, 4000))
    T += y ** (-4000.5) / 4000 if y < 1.001 else 0.0
    S = sum(v * (y / n - 1) for n, v in lam.items() if n <= y + 1e-12)
    AN = math.log(c['N']) - 2 * math.log(2 * math.pi) + 4 - 2 * EG - 4 * math.log(2)
    return d * AN + 4 - 2 * T - 2 * S


def main(mode, scr):
    import importlib.util
    spec = importlib.util.spec_from_file_location('r220', os.path.join(HERE, 'r220.py'))
    R = importlib.util.module_from_spec(spec); spec.loader.exec_module(R)
    th = json.load(open(os.path.join(OUT, 'r220_theory.json')))
    try:
        import cypari2
        pari = cypari2.Pari()
    except Exception:
        pari = None
    ps = primes_to(PMAX)
    mp.mp.dps = 30
    own = {}; gps = {}
    for name, c in CUR.items():
        print(f'--- {name}')
        ap = {int(p): count_ap(c, int(p)) for p in ps}
        own[name] = ap
        check(f'{name} A: a_2..a_13 by point counting', [ap[p] for p in (2, 3, 5, 7, 11, 13)] == c['ap'])
        check(f'{name} A: Hasse bound for all p < {PMAX}', all(a * a <= 4 * p for p, a in ap.items()))
        if pari is not None:
            co = '[0,-1,1,-10,-20]' if name == '11a' else '[0,0,1,-1,0]'
            pari(f'E=ellinit({co})')
            pv = [int(v) for v in pari(f'apply(p->ellap(E,p),primes([2,{PMAX}]))')]
            check(f'{name} A: point counting = PARI ellap for all {len(ps)} primes < {PMAX}',
                  pv == [ap[int(p)] for p in ps])
        z = np.load(os.path.join(scr, f'zeros_{name}.npy')); gp = z[z > 0]; gps[name] = gp
        T = th['TZ']
        if mode == 'pre':
            a = an_table(c, ap, 160)
            # B: series for the completed L-function
            fe = abs(Lam_ar(c, a, mp.mpf('1.3')) - c['eps'] * Lam_ar(c, a, mp.mpf('0.7')))
            check(f'{name} B: series symmetric with root number {c["eps"]:+d}', fe < mp.mpf(10) ** -25)
            cen = Lam_ar(c, a, mp.mpf(1))
            if c['rank'] == 0:
                check(f'{name} B: L(1) != 0 (rank 0)', abs(cen) > 0.1, f'Lambda(1) = {mp.nstr(cen, 10)}')
            else:
                d1 = mp.diff(lambda s: Lam_ar(c, a, s), 1)
                check(f'{name} B: simple central zero (rank 1)', abs(cen) < mp.mpf(10) ** -25 and abs(d1) > 0.1,
                      f"Lambda'(1) = {mp.nstr(d1, 10)}")
            f = (lambda t: mp.re(Lam_ar(c, a, 1 + 1j * t))) if c['eps'] == 1 else (lambda t: mp.im(Lam_ar(c, a, 1 + 1j * t)))
            z = np.load(os.path.join(scr, f'zeros_{name}.npy')); gp = z[z > 0]
            mine = [float(mp.findroot(f, float(g))) for g in gp[:3]]
            check(f'{name} B: first zero {mine[0]:.8f} against {c["z1"]}', abs(mine[0] - c['z1']) < 2e-8)
            check(f'{name} B: first three zeros of PARI are zeros of the own series',
                  max(abs(m - g) for m, g in zip(mine, gp[:3])) < 1e-9)
            # sign changes of the own series on [0.5, 30] against PARI's zero count there
            ts = np.arange(0.5, 30.0001, 0.05)
            vals = [float(f(t) * mp.exp(mp.pi * t / 2)) for t in ts]
            nch = sum(1 for u, v in zip(vals, vals[1:]) if u * v < 0)
            check(f'{name} B: sign changes on [0.5, 30] = PARI zero count', nch == int(np.sum((gp > 0.5) & (gp < 30))),
                  f'{nch}')
            c1_series = 2 * float(mp.re(mp.diff(lambda s: mp.log(Lam_ar(c, a, s)), mp.mpf('1.5'))))
            c1_zero = 4 * c['rank'] + 2 * float(np.sum(1 / (0.25 + gp ** 2)))
            T = th['TZ']
            tail = 2 * (math.log(math.sqrt(c['N']) * T / (2 * math.pi)) + 1) / (math.pi * T)
            c1_reg = th['curves'][name]['c1']
            print(f'    c_1: series {c1_series:.9f}; zeros {c1_zero:.9f} + tail {tail:.9f} = {c1_zero + tail:.9f}; r220 {c1_reg:.9f}')
            check(f'{name} B: c_1 from the own series = r220 (PARI lfun) to 1e-9', abs(c1_series - c1_reg) < 1e-9)
            check(f'{name} C: c_1 numerical Hadamard (zeros + tail) to 2e-5', abs(c1_zero + tail - c1_series) < 2e-5)
        # C: zero sum against the closed form coded again
        lam = lam_f(c, ap, 12)
        for d in (0.1, 0.5, 1.0, 1.5, 2.0, 2.5, 3.7):
            s = math.sqrt(1 + d); u = math.log(1 + d)
            hz = ((s - 1) ** 2 + 4 * s * np.sin(u * gp / 2) ** 2) / (0.25 + gp ** 2)
            zs = 2 * float(np.sum(hz)) + c['rank'] * 4 * (s - 1) ** 2
            # tail from the smooth density, own route: constant part in closed form, oscillating part by
            # four terms of integration by parts; at a corner y = n the resonant prime-power term 2 Lam_f(n)/(pi T) is added
            lg = lambda g: mp.log(math.sqrt(c['N']) * g / (2 * mp.pi)) / mp.pi
            tl = 2 * (s * s + 1) * (math.log(math.sqrt(c['N']) * T / (2 * math.pi)) + 1) / (math.pi * T)
            fo = lambda g: lg(g) / (g * g)          # int_T^inf cos(u g) fo(g) dg by repeated integration by parts
            osc = (-math.sin(u * T) * float(fo(T)) / u - math.cos(u * T) * float(mp.diff(fo, T)) / u ** 2
                   + math.sin(u * T) * float(mp.diff(fo, T, 2)) / u ** 3 + math.cos(u * T) * float(mp.diff(fo, T, 3)) / u ** 4)
            tl -= 4 * s * osc
            nn = int(round(1 + d))
            if abs(1 + d - nn) < 1e-12:
                tl += 2 * lam.get(nn, 0.0) / (math.pi * T)
            cf = K_closed2(c, lam, d)
            check(f'{name} C: zero sum + tail = closed form at delta {d}', abs(zs + tl - cf) < 6 * (2 + d) / T ** 2,
                  f'{zs + tl:.7f} {cf:.7f} diff {zs + tl - cf:+.1e}')
            check(f'{name} C: closed form coded twice at delta {d}', abs(cf - R.K_closed(name, d)) < 1e-10)
        # corners: numerical slope jump of the closed form
        for n in (2, 3, 4, 5):
            e = 1e-6; d0 = n - 1
            jl = (K_closed2(c, lam, d0) - K_closed2(c, lam, d0 - e)) / e
            jr = (K_closed2(c, lam, d0 + e) - K_closed2(c, lam, d0)) / e
            check(f'{name} C: slope jump of delta D_f at delta = {d0} is -2 Lam_f({n})/{n} = {-2 * lam.get(n, 0) / n:+.5f}',
                  abs((jr - jl) - (-2 * lam.get(n, 0.0) / n)) < 1e-4)
        if mode != 'pre':
            continue
        # D: Monte Carlo of the random-phase model against the analytic variance
        rng = np.random.default_rng(220 + c['N'])
        g60 = gp[gp < 60]
        for combo, lab in (([(1.0, 1.0)], 'level delta = 1'), ([(1.0, 0.9), (-2.0, 1.0), (1.0, 1.1)], 'second difference at 1')):
            L = 8.0; t = np.linspace(0, L, 16001)[:-1]
            cenv = [-2 * c['rank'] * (math.sqrt(1 + d) - 1) for _, d in combo]
            W = [R.wz(g60, d) for _, d in combo]
            Eph = np.exp(1j * np.outer(t, g60))
            vals = []
            for _ in range(300):
                ph = np.exp(2j * np.pi * rng.random(len(g60)))
                tot = 0.0
                for (ci, d), w, a0 in zip(combo, W, cenv):
                    Q = a0 + 2 * np.real(Eph @ (w * ph))
                    tot += ci * np.mean(Q * Q)
                vals.append(tot)
            sd_mc = float(np.std(vals)); mean_mc = float(np.mean(vals))
            sd_an = math.sqrt(R.rp_var(g60, combo, L, cenv if c['rank'] else None))
            mean_an = sum(ci * (2 * float(np.sum(np.abs(w) ** 2)) + a0 * a0) for (ci, d), w, a0 in zip(combo, W, cenv))
            check(f'{name} D: random-phase sd, analytic against 300 draws ({lab})',
                  abs(sd_mc / sd_an - 1) < 0.15 and abs(mean_mc - mean_an) < 4 * sd_an / math.sqrt(300),
                  f'analytic {sd_an:.5f} MC {sd_mc:.5f}; mean {mean_mc:.5f} against {mean_an:.5f}')
    if mode == 'post':
        print('--- E: the prime side recomputed')
        g = np.load(os.path.join(scr, 'r220_grid.npz'))
        pr = json.load(open(os.path.join(OUT, 'r220_primes.json')))
        h = math.log(2) / 13860; u0 = math.log(1e4)
        Jn = len(g['psi_11a']) - 1
        check('E: grid length', Jn == int(math.floor(math.log(1e4) / h + 1e-9)))
        mang = {}
        for p in [int(q) for q in ps]:
            q = p
            while q <= PMAX:
                mang[q] = math.log(p); q *= p
        for name, c in CUR.items():
            lam = lam_f(c, own[name], PMAX)
            ns = np.array(sorted(lam)); lv = np.array([lam[int(n)] for n in ns])
            cs = np.cumsum(lv)
            for j in (0, 3000, 9000, 13860):
                x = math.exp(u0 + j * h)
                direct = float(cs[np.searchsorted(ns, x * (1 + 1e-12), side='right') - 1])
                check(f'{name} E: psi_f(x_j = {x:.2f}) direct sum over own a_p', abs(direct - g['psi_' + name][j]) < 1e-8,
                      f'{direct:.9f} {float(g["psi_" + name][j]):.9f}')
        ns = np.array(sorted(mang)); cs = np.cumsum([mang[int(n)] for n in ns])
        for j in (0, 13860):
            x = math.exp(u0 + j * h)
            direct = float(cs[np.searchsorted(ns, x * (1 + 1e-12), side='right') - 1])
            check(f'zeta E: psi(x_j = {x:.2f}) direct', abs(direct - g['psi_zeta'][j]) < 1e-7)
        xs = np.exp(u0 + h * np.arange(Jn + 1))

        def est(a, b, d0, kmax=None):
            k = int(round(math.log(1 + d0) / h)); km = k if kmax is None else kmax
            tot = 0.0; n = Jn - km + 1; d = math.exp(k * h) - 1
            for j0 in range(0, n, 50000):                     # own loop in blocks, own subtraction
                j1 = min(j0 + 50000, n)
                xa = xs[j0:j1]
                Ma = g['psi_' + a][j0 + k:j1 + k] - g['psi_' + a][j0:j1] - (d * xa if a == 'zeta' else 0)
                Mb = g['psi_' + b][j0 + k:j1 + k] - g['psi_' + b][j0:j1] - (d * xa if b == 'zeta' else 0)
                tot += float(np.sum(Ma * Mb / xa))
            return tot / n, d
        r1 = r2 = r4 = r5 = r1b = r2b = True
        for name, c in CUR.items():
            lam = lam_f(c, own[name], 12)
            for row, reg in zip(pr['levels'][name], th['curves'][name]['levels']):
                v, d = est(name, name, reg['nominal'])
                Dc = K_closed2(c, lam, d) / d
                check(f'{name} E: D_f at delta {d:.5f} recomputed', abs(v / d - row['measured']) < 1e-9 and abs(Dc - row['D']) < 1e-9,
                      f'{v / d:.5f} closed {Dc:.5f} z {(v / d - Dc) / reg["se"]:+.2f}')
                r1 &= abs(v / d - Dc) <= 3.5 * reg['se']
                if abs(Dc - reg['Dzeta']) > 10 * reg['se']:
                    r4 &= abs(v / d - reg['Dzeta']) > 5 * reg['se']
            for row, reg in zip(pr['corners'][name], th['curves'][name]['corners']):
                d0 = reg['delta0']; st = reg['step']; km = int(round(math.log(1 + d0 + st) / h))
                Ks = [est(name, name, dd, km) for dd in (d0 - st, d0, d0 + st)]
                s2 = Ks[0][0] - 2 * Ks[1][0] + Ks[2][0]
                pred = sum(ci * K_closed2(c, lam, kk[1]) for ci, kk in zip((1, -2, 1), Ks))
                check(f'{name} E: second difference at delta = {d0:g} recomputed', abs(s2 - row['S2']) < 1e-9 and abs(pred - row['pred']) < 1e-9,
                      f'{s2:+.6f} pred {pred:+.6f}')
                r2 &= abs(s2 - pred) <= 3.5 * reg['se']
                if abs(reg['S2'] - reg['S2_cornerless']) > 10 * reg['se']:
                    r2 &= abs(s2 - reg['S2_cornerless']) > 5 * reg['se']
            for row, reg in zip(pr['levelsZ'][name], th['curves'][name]['levels']):
                v, d = est(name, name, reg['nominal'])
                zs = 2 * float(np.sum(((math.sqrt(1 + d) - 1) ** 2 + 4 * math.sqrt(1 + d) * np.sin(math.log(1 + d) * gps[name] / 2) ** 2)
                                      / (0.25 + gps[name] ** 2))) + c['rank'] * 4 * (math.sqrt(1 + d) - 1) ** 2
                kc = v - (reg['ZT'] - zs)
                check(f'{name} E: zero-corrected K at delta {d:.5f} recomputed (own diagonal sum)', abs(kc - row['Kcorr']) < 1e-9,
                      f'{kc:.5f} closed {K_closed2(c, lam, d):.5f} diff {kc - K_closed2(c, lam, d):+.5f}')
                r1b &= abs(kc - K_closed2(c, lam, d)) <= 0.002 * (2 + d)
            for row, reg in zip(pr['cornersZ'][name], th['curves'][name]['cornersZ']):
                d0 = reg['delta0']; km = int(round(math.log(1 + d0 + 0.1) / h)); n0 = int(round(d0 + 1))
                Ks = [est(name, name, dd, km) for dd in (d0 - 0.1, d0, d0 + 0.1)]
                kc = [kk[0] - (zt - zs) for kk, zt, zs in zip(Ks, reg['ZT'], reg['ZS'])]
                s2 = kc[0] - 2 * kc[1] + kc[2]
                pred = sum(ci * K_closed2(c, lam, kk[1]) for ci, kk in zip((1, -2, 1), Ks))
                lam0 = {k_: v_ for k_, v_ in lam.items() if k_ != n0}
                nocorner = sum(ci * K_closed2(c, lam0, kk[1]) for ci, kk in zip((1, -2, 1), Ks))
                tol = 0.002 * (2 + d0)
                check(f'{name} E: zero-corrected second difference at delta = {d0:g} recomputed', abs(s2 - row['S2']) < 1e-9
                      and abs(pred - row['pred']) < 1e-9 and abs(nocorner - row['cornerless']) < 1e-9, f'{s2:+.6f} pred {pred:+.6f}')
                r2b &= abs(s2 - pred) <= tol
                if abs(pred - nocorner) > 2 * tol:
                    r2b &= abs(s2 - nocorner) > tol
            em = float(np.mean(g['psi_' + name] / np.sqrt(xs)))
            check(f'{name} E: mean of E_f recomputed', abs(em - pr['Emean'][name]['measured']) < 1e-9, f'{em:+.5f}')
        for row in pr['cross']:
            a, b = row['pair'].split('.')
            v, d = est(a, b, row['delta'])
            check(f'E: cross term {row["pair"]} at {d:.4f} recomputed', abs(v / d - row['measured']) < 1e-9)
            r5 &= abs(v / d) <= 3.5 * row['se']
        e11, e37 = pr['Emean']['11a'], pr['Emean']['37a']
        r3 = (abs(e11['z']) <= 3.5 and abs(e37['z']) <= 3.5 and abs(e37['measured']) > 5 * e37['se']
              and abs(e11['measured'] + 2) > 5 * e11['se'])
        mine = dict(R1=bool(r1), R1b=bool(r1b), R2=bool(r2), R2b=bool(r2b), R3=bool(r3), R4=bool(r4), R5=bool(r5))
        print('    rules recomputed:', mine, ' r220:', pr['rules'])
        check('E: rule outcomes R1, R1b, R2, R2b, R3, R4, R5 agree with r220_primes.json', all(mine[k] == pr['rules'][k] for k in mine))
    print(f'{"FAIL" if fails else "PASS"}: {len(fails)} failed checks' + (': ' + '; '.join(fails) if fails else ''))
    json.dump(dict(mode=mode, failed=fails), open(os.path.join(OUT, f'r220_check_{mode}.json'), 'w'), indent=1)
    return not fails


if __name__ == '__main__':
    if len(sys.argv) != 3 or sys.argv[1] not in ('pre', 'zero', 'post'):
        print('usage: r220_check.py <pre|zero|post> <scratch dir>'); sys.exit(2)
    if not os.path.isdir(sys.argv[2]):
        print('scratch dir does not exist:', sys.argv[2]); sys.exit(2)
    sys.exit(0 if main(sys.argv[1], sys.argv[2]) else 1)
