# Ladder comparison with the full USp model (rmt_full npz: R[a] columns Dgue, Dfull, EF+sq, Var_full-li) and the semiclassical table (rmt_sat npz),
# plus the statistical error of each measured T'_a: std = sqrt(2 sum_m Phi^2 pi_m^2)/(Den W^2) (S_m Gaussian, independent moduli).
import sys, math, numpy as np; from sympy import mobius
M = float(sys.argv[1]); dat = np.load(sys.argv[2]); full = np.load(sys.argv[3]); sat = np.load(sys.argv[4]); rows = np.load(sys.argv[5]); DW2 = float(sys.argv[6])
mm, S, PI, m0 = dat['mm'], dat['S'].astype(float), dat['PI'].astype(float), dat['m0']
Phi = lambda x: x ** 4 * np.exp(-x * x / 2)
issq = np.zeros(int(mm.max()) + 1, dtype=bool); issq[np.arange(1, math.isqrt(int(mm.max())) + 1) ** 2] = True; nonsq = ~issq[mm]
par1 = (m0 % 4 == 3).astype(int)
def table(npz, col):
    lq = np.log(npz['qs']); R0 = npz['R0'][:, col] if 'R0' in npz else npz['D0']; R1 = npz['R1'][:, col] if 'R1' in npz else npz['D1']
    f = lambda q, a: np.interp(np.log(q), lq, R0 if a == 0 else R1)
    return np.where(par1 == 0, f(m0, 0), f(m0, 1)), np.where(par1 == 0, f(4 * m0, 1), f(4 * m0, 0))
q4 = lambda t: 0.25 * (t[0] + t[1])
E_sat = q4(table(sat, 0)); E_gue = q4(table(full, 0)); E_var = q4(table(full, 3)); mu1, mu2 = table(full, 2)
E_full = E_var + 0.25 * (mu1 ** 2 + mu2 ** 2) + 0.5 * mu1 * mu2      # E[S^2 - pi] = (Var_1 + Var_2 - 2 li)/4 + (E A_1 + E A_2)^2 / 4
li = float(full['li']); pi_all_actual = 2 * len(dat['Q'])   # not exact (primes 3 mod 4 not stored); shift li -> actual count noted in the text
E2 = S ** 2 - PI
print("%4s %3s | %9s %9s %7s | %9s %9s %9s %9s" % ('a', 'mu', "T'_a data", "C'/DW2", 'std', 'semicl', 'GUE full', 'USp full', 'USp-C'))
cd = cs = cg = cf = 0.0
for r in rows:
    a = int(r[0]); mu = int(mobius(a)); w = Phi(a * a * mm / M) * nonsq
    std = math.sqrt(2 * (w ** 2 * PI ** 2).sum()) / DW2
    ps, pg, pf = (w * E_sat).sum() / DW2, (w * E_gue).sum() / DW2, (w * E_full).sum() / DW2
    cd += mu * r[4]; cs += mu * ps; cg += mu * pg; cf += mu * (pf - r[3])
    # USp full model predicts (H - mf)/DW2 directly (it contains the plateau); its T' prediction is pf - C'/DW2
    print("%4d %3d | %9.4f %9.4f %7.3f | %9.4f %9.4f %9.4f %9.4f   cum: data %.3f semicl %.3f gue %.3f usp-C %.3f" % (a, mu, r[4], r[3], std, ps, pg, pf, pf - r[3], cd, cs, cg, cf))
print('\nprofile (units of pi/Pbar): data, semiclassical, GUE-full, USp-full (all as E[S^2 - pi]/pi; kernel law = -1)')
Pbar = float(dat['Q'].mean()); unit = len(dat['Q']) / Pbar
edges = Pbar * np.array([0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.7, 0.9, 1.1, 1.4, 1.8, 2.2, 2.8, 3.5, 4.5, 5.5, 7, 9, 11, 13.7])
for i in range(len(edges) - 1):
    sel = nonsq & (mm >= edges[i]) & (mm < edges[i + 1])
    if sel.sum() < 3: continue
    P = PI[sel].sum()
    print('  m/Pbar in [%5.2f, %5.2f)  data %+6.2f  semicl %+6.2f  gue %+6.2f  usp %+6.2f  (usp var-li only %+6.2f)  n=%d' % (edges[i] / Pbar, edges[i + 1] / Pbar, E2[sel].sum() / P / unit, E_sat[sel].sum() / P / unit, E_gue[sel].sum() / P / unit, E_full[sel].sum() / P / unit, E_var[sel].sum() / P / unit, sel.sum()))
