import sys, math
sys.path.insert(0, '.')
from ps import *
q = 3
def g3_local(q, d):
    Q = float(q) ** d
    return (0.0, 2.0 / (Q - 3))
K = 60
Y3 = euler_series(q, g3_local, K, dmin=2)
logC3 = 0.0
for d in range(2, 400):
    u = float(q) ** (-d)
    logC3 += nirr(q, d) * math.log1p((-3 * u * u + u ** 3) / (1 - u) ** 3)
C3 = math.exp(logC3)
def sumS3(n):
    return C3 * (9 / 4) ** 3 * sum(Y3[k] * (3.0 ** (n - 3 - k) - 1) for k in range(0, n - 2))
if __name__ == "__main__":
    for line in open('q4exact3_small.txt').readlines() + open('q4exact3_10.txt').readlines():
        f = line.split(); d = dict(zip(f[0::2], f[1::2]))
        n = int(d['n'])
        print(n, d['sumS3'], "%.12f" % sumS3(n))
