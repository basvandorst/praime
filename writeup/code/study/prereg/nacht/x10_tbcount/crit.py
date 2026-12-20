import sys
from collections import Counter
from f2 import *


def hasse(f, j):
    r = 0
    n = 0
    while f >> n:
        if (f >> n) & 1 and (n & j) == j:
            r ^= 1 << (n - j)
        n += 1
    return r


def inv_mod(y, m):
    r0, r1, s0, s1 = m, pmod2(y, m), 0, 1
    while r1 != 1:
        if r1 == 0:
            return None
        q, r = pdiv2(r0, r1)
        r0, r1 = r1, r
        s0, s1 = s1, s0 ^ clmul(q, s1)
    return pmod2(s1, m)


def trace_mod(y, m):
    a = m.bit_length() - 1
    t = 0
    for i in range(a):
        t ^= (pmod2(y << i, m) >> i) & 1
    return t


def mm(x, y, m):
    return pmod2(clmul(x, y), m)


def crit_sqfree(L):
    A = sqrt2(deriv2(L))
    a = A.bit_length() - 1
    if a == 0:
        return True
    d2 = pmod2(hasse(L, 2), A)
    d3i = inv_mod(hasse(L, 3), A)
    K = mm(mm(d2, mm(d2, d2, A), A), mm(d3i, d3i, A), A)
    Lm = pmod2(L, A)
    p = 1
    for i in range(a):
        if trace_mod(mm(p, K, A), A):
            return False
        p = mm(p, Lm, A)
    return True


def main():
    for d in [int(x) for x in sys.argv[1].split(',')]:
        tb = set(int(l, 2) for l in open('tb_list_d%d.txt' % d))
        c = Counter()
        for low in range(0, 1 << d, 2):
            L = low | (1 << d)
            dL = deriv2(L)
            if not dL:
                continue
            A = sqrt2(dL)
            sq = gcd2(A, deriv2(A)) == 1
            if not sq:
                c[('nonsq', L in tb)] += 1
                continue
            c[('sq', crit_sqfree(L), L in tb)] += 1
        print(d, sorted(c.items()), flush=True)


if __name__ == "__main__":
    main()
