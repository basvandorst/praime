import sys
from collections import Counter
from f2 import *
from nonsq import factor, ram, crit_on


def classify(L):
    A = sqrt2(deriv2(L))
    fac = factor(A)
    As = 1
    ok_mult = True
    for p, m in fac:
        if m == 1:
            As = clmul(As, p)
        else:
            e = ram(L, p)
            if e % 2 == 0 and e != 2 * m:
                ok_mult = False
    sq = all(m == 1 for p, m in fac)
    return A.bit_length() - 1, sq, crit_on(L, As) and ok_mult


def main():
    d = int(sys.argv[1])
    c = Counter()
    for low in range(0, 1 << d, 2):
        L = low | (1 << d)
        a, sq, pred = classify(L)
        c[(a, sq, pred)] += 1
    for k in sorted(c):
        print(d, k, c[k])
    print(d, 'sqfree TB pred', sum(v for k, v in c.items() if k[1] and k[2]), 'of', sum(v for k, v in c.items() if k[1]))
    print(d, 'nonsq R2 pred', sum(v for k, v in c.items() if not k[1] and k[2]), 'of', sum(v for k, v in c.items() if not k[1]))


if __name__ == '__main__':
    main()
