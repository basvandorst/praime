import sys, glob
sys.path.insert(0, '.')
from ps import *
from pred import S0, x_local, psid_local
from s3sum import sumS3
q = 3
K = 200
X = euler_series(q, x_local, K)
PD = euler_series(q, psid_local, K)
s0 = S0(q)
exact = {}
for fn in ['q4exact3_small.txt', 'q4exact3_10.txt', 'q4exact3_11.txt']:
    try:
        for line in open(fn):
            f = line.split()
            if f and f[0] == 'n':
                d = dict(zip(f[0::2], f[1::2]))
                exact[int(d['n'])] = float(d['Dqn'])
    except FileNotFoundError:
        pass
out = []
for fn in sorted(glob.glob('kappa3_*.txt'), key=lambda s: int(s.split('_')[1].split('.')[0])):
    d = {}
    for line in open(fn):
        f = line.split()
        if not f:
            continue
        if f[0] == 'n' and f[2] == 'I':
            d['n'] = int(f[1]); d['I'] = int(f[3])
        if f[0] == 'EXACT':
            d['A2'] = int(f[4]) * 10 ** 18 + int(f[6]); d['cube'] = int(f[8]); d['p'] = int(f[10])
        if f[0] == 'sumA2':
            d['S2'] = float(f[3]); d['SA'] = float(f[5])
        if f[0] == 'RESULT':
            d['kappa'] = float(f[4]); d['SE'] = float(f[6]); d['ksr'] = float(f[8])
    n, I = d['n'], d['I']
    qn = q ** n
    nadm = qn - 1
    base = I * I / qn
    nb = nadm * base
    S3 = sumS3(n)
    N3pred = I ** 3 / qn ** 2 * S3
    T = d['cube']
    T += d['p'] * round((N3pred + I - T) / d['p'])
    N3 = T - I
    N4 = d['A2'] - I * (I - 1) - 2 * N3
    Dq = exact.get(n, -s0 * s0 * br(X, q, n) - 2 * br(PD, q, n))
    Q4 = qn * (d['S2'] + Dq)
    N4pred = I ** 4 / qn ** 3 * Q4
    T1 = I * (I - 1) / nb
    T2 = 2 * N3pred / nb
    T3 = I ** 4 / qn ** 2 * Dq / nb
    SE = d['SE']
    e3 = 2 * (N3 - N3pred) / nb
    e4 = (N4 - N4pred) / nb
    tot = T1 + T2 + T3 + SE + e3 + e4
    b3 = qn * (N3 - N3pred) / N3pred
    b4 = qn * (N4 - N4pred) / N4pred
    out.append((n, d['kappa'], tot, T1, T2, T3, SE, e3, e4, b3, b4, n in exact))
print("| n | kappa_meas | sum of parts | T1 diag | T2 3-pt | T3 4-pt div | SE cross | HL3 err | HL4 err | b3 = q^n rel err N3 | b4 = q^n rel err N4 |")
print("|---|---|---|---|---|---|---|---|---|---|---|")
for r in out:
    n, k, tot, T1, T2, T3, SE, e3, e4, b3, b4, ex = r
    print("| %d | %.6f | %.6f | %.6f | %.6f | %.6f%s | %+.6f | %+.6f | %+.6f | %+.2f | %+.2f |" % (n, k, tot, T1, T2, T3, '*' if ex else '', SE, e3, e4, b3, b4))
print()
print("| n | n^2 SE | n^2 HL3err | n^2 HL4err | n^2 (SE+errs) | n^2(kappa-1/2)+c n |")
print("|---|---|---|---|---|---|")
for r in out:
    n, k, tot, T1, T2, T3, SE, e3, e4, b3, b4, ex = r
    print("| %d | %+.2f | %+.2f | %+.2f | %+.2f | %+.2f |" % (n, n * n * SE, n * n * e3, n * n * e4, n * n * (SE + e3 + e4), n * n * (k - 0.5) + 2.896597974080721 * n))
