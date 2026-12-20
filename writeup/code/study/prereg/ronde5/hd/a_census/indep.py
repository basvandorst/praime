import sys, cmath, math
from fractions import Fraction
e, P, m = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
N = (1 << e) - 1
def mul(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        b >>= 1; a <<= 1
        if a >> e & 1: a ^= P
    return r
def pw(a, k):
    r = 1
    while k:
        if k & 1: r = mul(r, a)
        a = mul(a, a); k >>= 1
    return r
fac = [q for q in range(2, N + 1) if N % q == 0 and all(q % d for d in range(2, int(q ** .5) + 1))]
g = next(g for g in range(2, 1 << e) if all(pw(g, N // q) != 1 for q in fac))
h = pw(g, N // m)
tab = {}
y = 1
for r in range(m): tab[y] = r; y = mul(y, h)
w = cmath.exp(2j * math.pi / m)
c = [0j] * e
for f in range(1, 1 << e):
    c[f.bit_length() - 1] += w ** tab[pw(f, N // m)]
q = []; s = 0
for x in c: s += x; q.append(s)
n = e - 2
a = [q[k] / q[n] for k in range(n + 1)]
z = [0.9 * cmath.exp(1j * (0.4 + 2 * math.pi * k / n)) for k in range(n)]
for it in range(500):
    for k in range(n):
        p = 0j
        for i in range(n, -1, -1): p = p * z[k] + a[i]
        d = 1
        for j in range(n):
            if j != k: d *= z[k] - z[j]
        z[k] -= p / d
th = sorted((-cmath.phase(x) / (2 * math.pi)) % 1 for x in z)
print("moduli |u|*sqrt2:", [round(abs(x) / math.sqrt(2), 12) for x in z])
for i in range(n):
    for j in range(i + 1, n):
        ph = (th[i] - th[j]) % 1
        fr = Fraction(ph).limit_denominator(1000)
        if abs(ph - fr) < 1e-11: print("pair", i, j, "phi", ph, "=", fr, "err", abs(ph - float(fr)))
