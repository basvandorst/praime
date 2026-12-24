import re, glob, numpy as np
from fractions import Fraction
rows = {}
for fn in glob.glob('n7_q*.log'):
    for l in open(fn):
        m = re.match(r'RESULT q=(\d+) Pi\(7,3..7\)=\[(.*?)\] ku=(-?\d+)/(\d+)', l)
        if m: rows[int(m.group(1))] = (list(map(int, m.group(2).split(','))), Fraction(int(m.group(3)), int(m.group(4))))
qs = sorted(rows); f = {q: 1 + float(rows[q][1]) for q in qs}
print('q   f(7;q)     q f      q f - 2    q^2(f - 2/q - 2/q^2)')
for q in qs: print('%2d  %.6f  %.4f  %+.4f  %+.3f' % (q, f[q], q * f[q], q * f[q] - 2, q * q * (f[q] - 2 / q - 2 / q / q)))
# least squares f = c/q + d/q^2 + e/q^3 on q >= 5
Q = np.array([q for q in qs if q >= 5], float); F = np.array([f[q] for q in qs if q >= 5])
A = np.stack([1 / Q, 1 / Q ** 2, 1 / Q ** 3], 1); sol, *_ = np.linalg.lstsq(A, F, rcond=None); res = F - A @ sol
print('fit f = c/q + d/q^2 + e/q^3 (q >= 5): c = %.4f d = %.4f e = %.4f ; residuals %s' % (*sol, np.round(res, 5)))
A2 = np.stack([1 / Q ** 2, 1 / Q ** 3], 1); sol2, *_ = np.linalg.lstsq(A2, F - 2 / Q, rcond=None); res2 = F - 2 / Q - A2 @ sol2
print('fit with c = 2 fixed: d = %.4f e = %.4f ; residuals %s ; q^2 * residuals %s' % (*sol2, np.round(res2, 5), np.round(res2 * Q * Q, 3)))
