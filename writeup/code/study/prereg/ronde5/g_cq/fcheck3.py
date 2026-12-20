import sys
sys.path.insert(0, '.')
from ps import *
from pred import S0, x_local, psid_local
q = 3
K = 200
X = euler_series(q, x_local, K)
PD = euler_series(q, psid_local, K)
s0 = S0(q)
def F(n):
    return -s0 * s0 * br(X, q, n) - 2 * br(PD, q, n)
rows = {}
for fn in sys.argv[1:]:
    for line in open(fn):
        f = line.split()
        if f and f[0] == 'n':
            d = dict(zip(f[0::2], f[1::2]))
            rows[int(d['n'])] = d
for n in sorted(rows):
    d = rows[n]
    Dq = float(d['Dqn'])
    sS3 = float(d['sumS3'])
    print("n=%2d  Dq^n exact=%14.6f  formula=%14.6f  diff=%+.6f   sumS3/3^n=%.6f (S0=%.6f)  [3^n S0 - sumS3]=%.4f" % (n, Dq, F(n), Dq - F(n), sS3 / 3 ** n, s0, 3 ** n * s0 - sS3))
