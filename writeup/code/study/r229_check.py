#!/usr/bin/env python3
"""Round 229, independent check (own code: no import of r229.py, r225.py, r220.py).

  C1  a_p of the three fresh curves for p <= 8e4 by own point counting (Legendre symbols); Hasse bound; pi(8e4)
  C2  psi_f on the grid from these a_p; own zero sums from the raw zero files; own closed form K_f and tail mass;
      L'/L(1) from the zeros (Hadamard sum) against PARI's value; the 27 cells q (window W1, cuts 250, 500, 1000,
      delta 0.1, 0.5, 1.5) against r229_blind.json
  C3  the swap function Z(r) at five r by an own Euler product (local factors from their four-fold definition,
      primes to 8e4 from C1, zeta(1+ir) by mpmath) against the table of r229.py; the two local identities
  C4  the swap part of six registered cell predictions from an own Z on an own r-grid (r <= 100, step 0.05)
  C5  the rules R1-R4 recomputed from the two JSON files with own linear algebra
  C6  sha256 of r229.py and of r229_predictions.json as registered in round229.txt
Usage: r229_check.py <scratch dir>     (the scratch dir of `r229.py fresh`: zeros, r229_const.json, r229_ztab.npz)
Exit code 0 on PASS, 1 on FAIL, 2 on a usage error.
"""
import sys, os, json, math, hashlib, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', '..', 'data', 'study')
REG = os.path.join(OUT, 'preregister', 'round229.txt')
PI = math.pi; EG = 0.5772156649015329
CURVES = {'17a': ([1, -1, 1, -1, -14], 17), '19a': ([0, 1, 1, -9, -15], 19), '37b': ([0, 1, 1, -23, -50], 37)}
CUTS = [250.0, 500.0, 1000.0]; DEL = [0.1, 0.5, 1.5]
h = math.log(2) / 13860; U0 = math.log(1e4)
PC = 80000


def primes_upto(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0]


def count_ap(coef, ps):
    """a_p = p - #{affine points} by Legendre symbols of 4x^3 + b2 x^2 + 2 b4 x + b6 (p odd); p = 2 by enumeration"""
    a1, a2, a3, a4, a6 = coef
    b2 = a1 * a1 + 4 * a2; b4 = 2 * a4 + a1 * a3; b6 = a3 * a3 + 4 * a6
    out = []
    for p in ps:
        p = int(p)
        if p == 2:
            n = sum((y * y + a1 * x * y + a3 * y - x ** 3 - a2 * x * x - a4 * x - a6) % 2 == 0 for x in range(2) for y in range(2))
            out.append(2 - n); continue
        x = np.arange(p, dtype=np.int64)
        f = (((4 * x % p) * x % p) * x + (b2 % p) * (x * x % p) + (2 * b4 % p) * x + b6 % p) % p
        chi = np.full(p, -1, dtype=np.int64); chi[(x * x) % p] = 1; chi[0] = 0
        out.append(-int(chi[f].sum()))
    return np.array(out, dtype=np.int64)


def local_c(p, a, bad, jmax):
    """c_j, j = -2..jmax, from the definition c_j = sum_{k=0..2} mu_f(p^k) lam_f(p^(k+j)) p^(-k-j/2)"""
    l1 = a / math.sqrt(p); lam = [1.0, l1]
    for _ in range(jmax + 3):
        lam.append(l1 * lam[-1] if bad else l1 * lam[-1] - lam[-2])
    mu = [1.0, -l1, 0.0 if bad else 1.0]
    return {j: sum(mu[k] * lam[k + j] * p ** (-k - j / 2.0) for k in range(3) if k + j >= 0) for j in range(-2, jmax + 1)}


def own_Z(rv, ps, ap, N):
    """Z(r) = |zeta(1+ir)|^2 prod_p E_p(ir) |1 - p^(-1-ir)|^2/(1 - 1/p)^2 on the array rv (primes ps)"""
    import mpmath
    lg = np.zeros(len(rv), complex)
    for p, a in zip(ps, ap):
        p = int(p); jmax = max(2, int(31.0 / math.log(p)) + 1)
        c = local_c(p, int(a), p == N, jmax); e = np.exp(1j * rv * math.log(p))
        E = sum(v * v * e ** j for j, v in c.items())
        lg += np.log(E * np.abs(1 - 1 / (p * e)) ** 2 / (1 - 1.0 / p) ** 2)
    z = np.array([complex(mpmath.zeta(mpmath.mpc(1, float(v)))) for v in rv])
    return np.abs(z) ** 2 * np.exp(lg)


def main(scr):
    t0 = time.time(); res = []
    pred = json.load(open(os.path.join(OUT, 'r229_predictions.json'))); bl = json.load(open(os.path.join(OUT, 'r229_blind.json')))
    con = json.load(open(os.path.join(scr, 'r229_const.json'))); ztab = np.load(os.path.join(scr, 'r229_ztab.npz'))
    ps = primes_upto(PC)
    import sympy
    res.append((f'C1 pi({PC}) = {len(ps)} (sympy {int(sympy.primepi(PC))})', len(ps) == int(sympy.primepi(PC))))
    j1 = int(math.ceil(math.log(10) / 2 / h - 1e-9)); ks = [int(round(math.log(1 + d) / h)) for d in DEL]
    npts = j1 + max(ks); u = U0 + h * np.arange(npts)
    worst_q = 0.0; worst_l = 0.0; aps = {}
    for name, (coef, N) in CURVES.items():
        ap = count_ap(coef, ps); aps[name] = ap
        hasse = bool(np.all(ap * ap <= 4 * ps)); aN = int(ap[list(ps).index(N)])
        res.append((f'C1 {name}: own a_p for {len(ps)} primes, Hasse bound holds, a_2..a_13 = {[int(v) for v in ap[:6]]}, a_N = {aN}',
                    hasse and abs(aN) == 1))
        # psi_f on the grid
        inc = np.zeros(npts + 1)
        for p, a in zip(ps, ap):
            p = int(p); lp = math.log(p); t = a / math.sqrt(p); s0, s1 = 2.0, t; q = p; k = 1
            while q <= math.exp(u[-1]) * (1 + 1e-9):
                if k == 1:
                    val = t
                elif p == N:
                    val = t ** k
                else:
                    s0, s1 = s1, t * s1 - s0; val = s1
                i = max(int(math.ceil((math.log(q) - U0) / h - 1e-9)), 0)
                if i < npts:
                    inc[i] += val * lp
                q *= p; k += 1
        E = np.cumsum(inc[:npts]) / np.exp(u / 2)
        z = np.load(os.path.join(scr, f'r229_zeros_{name}.npy')); g = np.sort(z[(z > 0) & (z <= CUTS[-1])])
        AN = math.log(N / (4 * PI * PI)) + 4 - 2 * EG - 4 * math.log(2)
        lT = math.log(math.sqrt(N) * CUTS[-1] / (2 * PI))
        c1 = 2 * float(np.sum(1 / (0.25 + g * g))) + 2 * (lT + 1) / (PI * CUTS[-1])       # Hadamard sum with the smooth tail
        lam1 = (c1 - AN) / 2; worst_l = max(worst_l, abs(lam1 - con[name]['lam1']))
        lam0 = -(c1 - 2 - lam1)
        Zs = -lam0 * np.exp(-u / 2) + 2 * np.exp(-u) + (2 / 3) * np.exp(-2 * u)
        lam2 = aps[name][0] / math.sqrt(2) * math.log(2)                                 # Lam_f(2)
        lo = 0.0
        for a, T in enumerate(CUTS):
            gb = g[(g > lo) & (g <= T)]; lo = T
            for b in range(0, npts, 4000):
                ph = np.outer(u[b:b + 4000], gb)
                Zs[b:b + 4000] -= (np.cos(ph) + 2 * gb * np.sin(ph)) @ (1 / (0.25 + gb * gb))
            RT = E - Zs; gk = g[g <= T]; rho = 0.5 + 1j * gk
            for i, (d0, k) in enumerate(zip(DEL, ks)):
                y = math.exp(k * h); d = y - 1; ry = math.sqrt(y)
                K = d * AN + 4 * (1 - ry) + 2 * d * math.log((ry + 1) / (ry - 1)) - (2 * lam2 * (y / 2 - 1) if y >= 2 else 0.0)
                V = K - 2 * float(np.sum(np.abs((np.exp(rho * math.log(y)) - 1) / rho) ** 2))
                q = float(np.mean((ry * RT[k:j1 + k] - RT[:j1]) ** 2)) - V
                worst_q = max(worst_q, abs(q - bl['q'][name][0][a][i]))
    res.append((f'C2 L\'/L(1) from the zeros (Hadamard sum, smooth tail) against PARI: largest difference {worst_l:.1e}', worst_l < 2e-5))
    res.append((f'C2 27 cells q (W1; cuts 250, 500, 1000; delta 0.1, 0.5, 1.5) from own a_p, zero sums and masses: largest difference {worst_q:.1e}',
                worst_q < 2e-6))
    # C3: Z(r)
    rt = ztab['r']; idx = [15, 50, 250, 1000, 3888]; worst = 0.0; ident = 0.0
    for name, (coef, N) in CURVES.items():
        zo = own_Z(rt[idx], ps, aps[name], N); zr = ztab['Zreg_' + name][idx] + 1 / rt[idx] ** 2
        worst = max(worst, float(np.max(np.abs(zo - zr) / (1 + np.abs(zr)))))
        for p, a in zip(ps[:40], aps[name][:40]):
            c = local_c(int(p), int(a), int(p) == N, int(40 / math.log(p)) + 2)
            ident = max(ident, abs(sum(v * v for v in c.values()) - 1), abs(sum(j * v * v for j, v in c.items())))
    res.append((f'C3 Z(r) at r = {", ".join(f"{rt[i]:.2f}" for i in idx)}: own Euler product (p <= {PC}) against the table (p <= 1e6): largest difference/(1 + |Z|) {worst:.4f}',
                worst < 0.005))   # truncation at 8e4: relative sd 0.0026
    res.append((f'C3 local identities sum c_j^2 = 1, sum j c_j^2 = 0 (p <= 173, from the definition): {ident:.1e}', ident < 1e-10))
    # C4: swap part of cell predictions: 17a and 37b, cut 1000, windows 3 and 4, delta 0.1 (index 0) and window 3 delta 1.5
    rg = (np.arange(2000) + 0.5) * 0.05; worst = 0.0; big = 0.0
    for name in ('17a', '37b'):
        N = CURVES[name][1]; Zr = own_Z(rg, ps[ps <= 20000], aps[name][ps <= 20000], N) - 1 / rg ** 2
        for wi, i in ((2, 0), (3, 0), (2, 2)):
            cell = pred['fresh'][name]['cells'][wi]; T = 1000.0; k = ks[i]; y = math.exp(k * h)
            L = (cell['j1'] - cell['j0']) * h; um = U0 + h * (cell['j0'] + cell['j1'] - 1) / 2; uH = 2 * math.log(math.sqrt(N) * T / (2 * PI))
            def dc(v):
                sinc = np.sin(rg * L / 2) / (rg * L / 2)
                return -(1 / (4 * PI)) * float(np.real(np.sum(Zr * np.exp(1j * rg * v) * sinc / (0.5 + 1j * rg)))) * 0.05
            sw = -(2 / (PI * T)) * (y * dc(um + k * h - uH) + dc(um - uH))
            worst = max(worst, abs(sw - cell['swap'][2][i])); big = max(big, abs(cell['swap'][2][i]))
    res.append((f'C4 swap part of six cell predictions from an own Z (p <= 2e4, r <= 100, step 0.05): largest difference {worst:.1e} '
                f'(largest value {big:.1e})', worst < 3e-5))
    # C5: rules
    x0 = x1 = d2 = num = n1 = t1 = 0.0
    for name in CURVES:
        for ci, cell in enumerate(pred['fresh'][name]['cells']):
            S = np.linalg.inv(np.array(cell['cov'])); lag = np.array(bl['lag'][name][ci]).ravel()
            m0 = np.array(cell['mu_H0']).ravel() + lag; m1 = np.array(cell['mu_H1']).ravel() + lag; q = np.array(bl['q'][name][ci]).ravel()
            x0 += (q - m0) @ S @ (q - m0); x1 += (q - m1) @ S @ (q - m1); d2 += (m1 - m0) @ S @ (m1 - m0)
            num += (m1 - m0) @ S @ (q - m0); n1 += m1 @ S @ m1; t1 += m1 @ S @ q
    ru = pred['rules']; amp = num / d2; b = t1 / n1
    own = dict(R1=bool(x1 <= ru['chi2_threshold']), R2=bool(x0 - x1 >= ru['margin']), R3=bool(abs(amp - 1) <= ru['R3_halfwidth']),
               R4=bool(abs(b - 1) <= ru['R4_halfwidth']))
    same = all(own[k_] == bl['rules'][k_] for k_ in own) and abs(x0 - bl['stats']['chi2_H0']) < 1e-6 and abs(x1 - bl['stats']['chi2_H1']) < 1e-6 \
        and abs(amp - bl['stats']['amp_corr']) < 1e-9
    res.append((f'C5 rules recomputed: chi2 H0 {x0:.2f}, H1 {x1:.2f} (limit {ru["chi2_threshold"]:.2f}), amplitude of the correction {amp:+.3f}, '
                f'of H1 {b:.3f}; outcomes {own}', same))
    # C6: hashes
    reg = open(REG).read()
    hs = {f: hashlib.sha256(open(f, 'rb').read()).hexdigest() for f in (os.path.join(HERE, 'r229.py'), os.path.join(OUT, 'r229_predictions.json'))}
    res.append(('C6 sha256 of r229.py and r229_predictions.json found in round229.txt; blind run used the registered predictions',
                all(v in reg for v in hs.values()) and bl['pred_sha256'] in reg))
    ok = True
    for nm, good in res:
        print(f'[{"ok" if good else "FAIL"}] {nm}', flush=True); ok &= bool(good)
    print(f'time {time.time()-t0:.0f}s')
    print('RESULT check:', 'PASS' if ok else 'FAIL', f'({sum(bool(g) for _, g in res)} of {len(res)})')
    return ok


if __name__ == '__main__':
    if len(sys.argv) != 2:
        print('usage: r229_check.py <scratch dir>'); sys.exit(2)
    need = ['r229_const.json', 'r229_ztab.npz'] + [f'r229_zeros_{n}.npy' for n in CURVES]
    if not os.path.isdir(sys.argv[1]) or not all(os.path.exists(os.path.join(sys.argv[1], f)) for f in need):
        print('the scratch dir must hold', ', '.join(need)); sys.exit(2)
    sys.exit(0 if main(sys.argv[1]) else 1)
