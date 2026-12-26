# gapH171 (loops 1061-1063): (A) exact identity Phi = 1 - a + psi(alpha) - psi(alpha - a) and the cell form
# of L_x at Y = 1e8; (B) behaviour of Phi-hat(r, r') along r at fixed r' (TV, sup, peak at r = r'/k);
# (C) exponent arithmetic for Huxley line by line vs the pair (1/6, 2/3).
import json, math, numpy as np
from fractions import Fraction
out = {}
psi = lambda u: u - np.floor(u) - 0.5
def a_exact(bp, gamma, W):
    m = np.full_like(bp, np.inf); kstar = np.zeros_like(bp, dtype=int); sgn = np.zeros_like(bp, dtype=int)
    for k in range(1, W + 1):
        kb = k * bp; d = kb - np.rint(kb); v = k * k * gamma + np.abs(d)
        better = v < m; m = np.where(better, v, m); kstar = np.where(better, k, kstar); sgn = np.where(better, np.sign(d).astype(int), sgn)
    return 1 - m, kstar, sgn
# (A) identity on a grid and the cell form at Y = 1e8
N = 1500; gamma = 1e-3; W = 60
al = (np.arange(N) + 0.5) / N; bp = (np.arange(N) + 0.5) / N
a, ks, sg = a_exact(bp, gamma, W)
Phi = (al[:, None] >= a[None, :]).astype(float)
ident = (1 - a)[None, :] + psi(al)[:, None] - psi(al[:, None] - a[None, :])
out['A_grid_max_err'] = float(np.abs(Phi - ident).max())
Y = 10**8; X = 4000; xs = np.arange(X + 1, 2 * X + 1)
alx = (Y / xs) % 1; bpx = (Y / xs**2) % 1; gx = Y / xs**3
Lx = np.zeros(X); cell = np.zeros(X); kk = np.zeros(X, int)
for i, x in enumerate(xs):
    g = gx[i]; Wx = int(1.2 * g**(-1/3)) + 2
    ax, k, s = a_exact(np.array([bpx[i]]), g, Wx); ax = ax[0]; k = int(k[0]); s = int(s[0])
    Lx[i] = 1.0 if alx[i] >= ax else 0.0; kk[i] = k
    # cell form: psi(Y (x + s k)/x^2 + k^2 gamma) with s = sign(k beta' - j)
    cell[i] = (1 - ax) + psi(Y / x) - psi(Y * (x + s * k) / x**2 + k * k * g)
out['A_cell_form'] = dict(Y=Y, X=X, max_err=float(np.abs(Lx - cell).max()), sumL=float(Lx.sum()), mean_k=float(kk.mean()), K0_mean=float(np.mean(1.1447 * gx**(-1/3))))
print("A: grid identity max err", out['A_grid_max_err'], "| cell form max err", out['A_cell_form']['max_err'], "sum L", Lx.sum())
# (B) lines of Phi-hat at fixed r'
res = {}
for gamma in (1e-3, 1e-4):
    N = 2048; W = int(1.6 / math.sqrt(gamma)) + 3
    al = (np.arange(N) + 0.5) / N; bp = (np.arange(N) + 0.5) / N
    a, ks, sg = a_exact(bp, gamma, W); K0 = 1.1447 * gamma**(-1/3)
    Phi = (al[:, None] >= a[None, :]).astype(float)
    F = np.fft.fft2(Phi) / (N * N)          # F[r, r']
    rows = []; peaks_ok = 0; tot = 0
    for rp in range(1, 61):
        line = F[:, rp]; mag = np.abs(line)
        rpos = np.arange(1, 400)
        tv = float(np.abs(np.diff(line[1:400])).sum()); sup = float(mag[1:400].max()); l1 = float(mag[1:400].sum())
        rmax = int(rpos[np.argmax(mag[1:400])])
        q = Fraction(rp, rmax); isline = (q.denominator == 1 and q.numerator <= K0 + 1)
        tot += 1; peaks_ok += int(isline)
        # mass on the resonance points r = rp/k (k | rp, k <= K0) within +-1 vs total
        pts = set()
        for k in range(1, int(K0) + 2):
            if rp % k == 0: pts.add(rp // k)
        onres = float(sum(mag[max(1, p - 1):p + 2].sum() for p in pts))
        rows.append(dict(rp=rp, sup=sup, tv=tv, l1=l1, rmax=rmax, ratio_rp_rmax=str(q), on_resonance_share=onres / l1 if l1 else 0.0))
    med_tv_sup = float(np.median([r['tv'] / r['sup'] for r in rows])); med_res = float(np.median([r['on_resonance_share'] for r in rows]))
    print(f"B gamma={gamma:g} K0={K0:.1f}: peak at r = r'/k for {peaks_ok}/{tot} lines; median TV/sup = {med_tv_sup:.2f}; median share of L1 on r = r'/k (+-1) = {med_res:.2f}")
    for r in rows[:12]: print("   ", r['rp'], f"sup={r['sup']:.4f} tv={r['tv']:.4f} l1={r['l1']:.4f} rmax={r['rmax']} r'/rmax={r['ratio_rp_rmax']} res_share={r['on_resonance_share']:.2f}")
    res[str(gamma)] = dict(K0=K0, peaks_on_lines=peaks_ok, lines=tot, median_tv_over_sup=med_tv_sup, median_resonance_share=med_res, rows=rows)
out['B'] = res
# (C) exponents: X = Y^theta
hux = 131/416; rowsC = []
for th in (1/3, 0.35, 0.3518, 10/27, 0.40, 0.4076, 4/9, 0.46, 0.5):
    pair = 1/9 + th/2; K0e = th - 1/3
    rowsC.append(dict(theta=th, pair_maxS=pair, huxley=hux, K0_exp=K0e, farey_pair_total=K0e + pair, huxley_line_total=K0e + hux, budget=1/3))
    print(f"C theta={th:.4f}: pair max|S| exp {pair:.4f}, Huxley {hux:.4f}, K0 exp {K0e:.4f}; totals: Farey+pair {K0e+pair:.4f}, Huxley line-by-line {K0e+hux:.4f} (budget 1/3)")
out['C'] = dict(rows=rowsC, huxley_line_range_eta=1/3 - hux, crossover_theta=2 * (hux - 1/9))
print("C: Huxley line-by-line range eta <", 1/3 - hux, "; crossover theta where Huxley beats the pair's max|S|:", 2 * (hux - 1/9))
json.dump(out, open('lines.json', 'w'), indent=1)
