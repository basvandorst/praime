from decimal import Decimal
from consts import irr, S0, M
import sys

ns = list(range(14, 28))
tab = {}
for n in ns:
    I = irr(n); base = Decimal(I * I) / Decimal(2) ** n
    for l in open("krv_%d.txt" % n):
        p = l.split()
        if p[0] == "PERDEG" and p[1].isdigit():
            k = int(p[1])
            tab[(n, k)] = (float(S0 / M * (Decimal(p[5]) - Decimal(p[6])) / base), p)
print("contribution of moduli of degree k to kappa_sr - kappa_sr^diag, (S0/M) sum_{deg d=k} w_d (V - Vdiag)/base")
print("k   " + " ".join("%7d" % n for n in ns))
for k in range(0, 25):
    row = []
    for n in ns:
        row.append("%+7.3f" % tab[(n, k)][0] if (n, k) in tab else "       ")
    print("%2d  " % k + " ".join(row))
for lo, hi in [(0, 7), (8, 12), (13, 30)]:
    print("deg %d-%d " % (lo, hi) + " ".join("%+7.3f" % sum(tab[(n, k)][0] for k in range(lo, hi + 1) if (n, k) in tab) for n in ns))
print()
print("rho_k = sum w V / sum w Vdiag per degree, and per-modulus V/Vdiag mean, sd; prime moduli mean, sd  (n=27, n=26)")
for n in (26, 27):
    print("n =", n)
    for k in range(2, n - 2):
        p = tab[(n, k)][1]
        print("  k=%2d count %8s rho_k %s  mean %s sd %s (N=%s)  primes mean %s sd %s (N=%s)" % (k, p[2], p[7], p[8], p[9], p[10], p[11], p[12], p[13]))
