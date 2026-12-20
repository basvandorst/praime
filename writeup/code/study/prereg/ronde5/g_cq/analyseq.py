import sys, glob
sys.path.insert(0, '.')
from ps import *
from pred import S0, x_local, psid_local, c_of_q
q = int(sys.argv[1])
K = 200
X = euler_series(q, x_local, K)
PD = euler_series(q, psid_local, K)
s0 = S0(q)
c = c_of_q(q)
print("q=%d  kappa_inf=1/2  c(q)=%.12f" % (q, c))
print("| n | kappa_meas | two-term | kappa_HL (derived, exact n) | SE term | residual n^2 | n(k-1/2)+c | sumE/base | checks |")
print("|---|---|---|---|---|---|---|---|---|")
for fn in sorted(glob.glob('kappa%d_*.txt' % q), key=lambda s: int(s.split('_')[1].split('.')[0])):
    d = {}
    for line in open(fn):
        f = line.split()
        if not f:
            continue
        if f[0] == 'q':
            d['n'] = int(f[3]); d['I'] = int(f[5])
        if f[0] == 'check':
            d['ok'] = (f[6] == '0' and f[8] == '0'); d['sE'] = float(f[10])
        if f[0] == 'RESULT':
            d['k'] = float(f[6]); d['SE'] = float(f[8])
    if 'k' not in d:
        continue
    n, I = d['n'], d['I']
    qn = float(q) ** n
    nadm = qn - 1
    t1 = qn * (1 - 1.0 / I) / nadm
    t2 = 2 * I * s0 / nadm
    F = -s0 * s0 * br(X, q, n) - 2 * br(PD, q, n)
    t3 = I * I / (qn * nadm) * F
    khl = t1 + t2 + t3
    res = d['k'] - khl - d['SE']
    print("| %d | %.6f | %.6f | %.6f | %+.6f | %+.2f | %+.4f | %.4f | %s |" % (n, d['k'], 0.5 - c / n, khl, d['SE'], res * n * n, n * (d['k'] - 0.5) + c, d['sE'], 'ok' if d['ok'] else 'FAIL'))
