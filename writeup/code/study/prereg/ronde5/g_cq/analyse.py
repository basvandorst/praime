import sys, glob, re
sys.path.insert(0, '.')
from ps import *
from pred import S0, x_local, psid_local
q = 3
K = 200
X = euler_series(q, x_local, K)
PD = euler_series(q, psid_local, K)
s0 = S0(q)
kinf = 0.5
c3 = 2.896597974080721
exact = {}
for fn in ['q4exact3_small.txt', 'q4exact3_10.txt', 'q4exact3_11.txt']:
    try:
        for line in open(fn):
            f = line.split()
            if f and f[0] == 'n':
                d = dict(zip(f[0::2], f[1::2]))
                exact[int(d['n'])] = (float(d['Dqn']), float(d['sumS3']))
    except FileNotFoundError:
        pass
rows = []
for fn in glob.glob('kappa3_*.txt'):
    I = None
    for line in open(fn):
        f = line.split()
        if f and f[0] == 'n' and len(f) > 3 and f[2] == 'I':
            I = int(f[3])
        if f and f[0] == 'RESULT':
            n = int(f[2]); k = float(f[4]); se = float(f[6]); ksr = float(f[8])
            rows.append((n, I, k, se, ksr))
rows.sort()
print("| n | kappa_meas | n(k-1/2)+c(3) | 150/n | G3 ok | kappa_HL (derived, exact n) | SE term | residual | residual n^2 | kappa_sr |")
print("|---|---|---|---|---|---|---|---|---|---|")
for n, I, k, se, ksr in rows:
    qn = float(q) ** n
    nadm = qn - 1
    if n in exact:
        Dq, sS3 = exact[n]
        src = 'x'
    else:
        Dq = -s0 * s0 * br(X, q, n) - 2 * br(PD, q, n)
        sS3 = qn * s0
        src = 'f'
    t1 = qn * (1 - 1.0 / I) / nadm
    t2 = 2 * I * sS3 / (qn * nadm)
    t3 = I * I / (qn * nadm) * Dq
    khl = t1 + t2 + t3
    stat = n * (k - kinf) + c3
    res = k - khl - se
    print("| %d | %.6f | %+.4f | %.3f | %s | %.6f%s | %+.6f | %+.6f | %+.2f | %.3f |" % (n, k, stat, 150.0 / n, 'yes' if abs(stat) <= 150.0 / n else 'NO', khl, '' if src == 'f' else '*', se, res, res * n * n, ksr))
