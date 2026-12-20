import sys
from collections import Counter
from f2 import *
from crit import hasse, inv_mod, trace_mod, mm

IRR = [p for p in range(2, 1 << 10) if all(pmod2(p, q) for q in range(2, p) if q.bit_length() * 2 - 2 <= p.bit_length())]


def factor(A):
    out = []
    for p in IRR:
        if A == 1:
            break
        m = 0
        while A != 1 and pmod2(A, p) == 0:
            A = pdiv2(A, p)[0]
            m += 1
        if m:
            out.append((p, m))
    return out


def ram(L, p):
    j = 1
    while pmod2(hasse(L, j), p) == 0:
        j += 1
    return j


def crit_on(L, P):
    a = P.bit_length() - 1
    if a == 0:
        return True
    d2 = pmod2(hasse(L, 2), P)
    d3i = inv_mod(hasse(L, 3), P)
    K = mm(mm(d2, mm(d2, d2, P), P), mm(d3i, d3i, P), P)
    Lm = pmod2(L, P)
    p = 1
    for i in range(a):
        if trace_mod(mm(p, K, P), P):
            return False
        p = mm(p, Lm, P)
    return True


def main():
    for d in [int(x) for x in sys.argv[1].split(',')]:
        tb = set(int(l, 2) for l in open('tb_list_d%d.txt' % d))
        c = Counter()
        for low in range(0, 1 << d, 2):
            L = low | (1 << d)
            A = sqrt2(deriv2(L))
            fac = factor(A)
            if all(m == 1 for p, m in fac):
                continue
            As = 1
            mult = []
            for p, m in fac:
                if m == 1:
                    As = clmul(As, p)
                else:
                    mult.append((m, ram(L, p)))
            wild = tuple(sorted((m, e) for m, e in mult if e % 2 == 0))
            c[(crit_on(L, As), wild, L in tb)] += 1
        print(d, flush=True)
        for k in sorted(c):
            print('   ', k, c[k])


if __name__ == '__main__':
    main()
