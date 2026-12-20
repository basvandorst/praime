import sys
from math import gcd, floor, ceil
from fractions import Fraction as Fr

def lsum(m, q, d):
    s = 0
    for _ in range(d):
        s += m % q
        m //= q
    return s

def a(m, q, d):
    N = q**d - 1
    m %= N
    l = lsum(m, q, d)
    return -(-l // (q - 1)) - 1

def direct_dim(b, es, N):
    E = sum(es)
    einf = N // gcd(N, E)
    fin = sum((b * e) // N for e in es)
    bound = Fr(b * E, N) - 1 - Fr(1, einf) - fin
    top = floor(bound)
    return max(0, top + 1)

def bouw(m, es, N):
    E = sum(es)
    s = sum(Fr((m * e) % N, N) for e in es) + Fr((-m * E) % N, N)
    return -1 + s

bad = 0
tot = 0
for q in [3, 4, 5, 7, 8, 9]:
    for d in [2, 3]:
        N = q**d - 1
        es = [pow(q, (-i) % d * 1, N) if False else pow(q, d - i if i else 0, N) for i in range(d)]
        es = [pow(q, (d - i) % d, N) for i in range(d)]
        g_rh = (-2 * N + d * (N - 1) + (N // (q - 1)) * (q - 2) + 2) // 2
        gsum = 0
        for b in range(1, N):
            dd = direct_dim(b, es, N)
            gsum += dd
            fb = bouw(b, es, N)
            fm = bouw(-b % N, es, N)
            tot += 1
            ok = (dd == fb) and (fb == a(b, q, d)) and (a(b, q, d) + a(-b, q, d) == (d - 2 if b % (q - 1) == 0 else d - 1))
            if not ok:
                bad += 1
                if bad < 10:
                    print("MISMATCH", q, d, b, dd, fb, fm, a(b, q, d), a(-b, q, d))
        print(q, d, "N", N, "genus RH", g_rh, "sum of direct eigen-dims", gsum, "e_i", es)
print("checked", tot, "bad", bad)
