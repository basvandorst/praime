import sys, random
from collections import Counter
from f2 import *
from predict import classify

N = 40


def is_tb(L, d, rng):
    a = (deriv2(L).bit_length() - 1) // 2
    kmax = 2 * a + 2
    c_odd = None
    got = 0
    while got < N:
        k = rng.randint(1, kmax) if got % 2 else rng.choice([2 * a + 1, 2 * a + 2])
        F = rng.getrandbits(k) | (1 << k)
        FL = compose2(F, L)
        if gcd2(FL, deriv2(FL)) != 1:
            continue
        got += 1
        e = lam2(FL) * (lam2(F) if d % 2 else 1)
        if k % 2 == 0:
            if e != 1:
                return False
        elif c_odd is None:
            c_odd = e
        elif e != c_odd:
            return False
    return True


def main():
    d = int(sys.argv[1])
    rng = random.Random(int(sys.argv[2]))
    c = Counter()
    with open('tb_list_d%d_x10.txt' % d, 'w') as fh:
        for low in range(0, 1 << d, 2):
            L = low | (1 << d)
            a, sq, pred = classify(L)
            tb = is_tb(L, d, rng)
            c[(a, sq, pred, tb)] += 1
            if tb:
                fh.write(bin(L)[2:] + '\n')
    for k in sorted(c):
        print(d, 'a,sqfree,pred,TB', k, c[k])
    print(d, 'TB total', sum(v for k, v in c.items() if k[3]))
    print(d, 'sqfree: pred&TB', sum(v for k, v in c.items() if k[1] and k[2] and k[3]), 'pred&!TB', sum(v for k, v in c.items() if k[1] and k[2] and not k[3]), '!pred&TB', sum(v for k, v in c.items() if k[1] and not k[2] and k[3]))
    print(d, 'nonsq: pred&TB', sum(v for k, v in c.items() if not k[1] and k[2] and k[3]), 'pred&!TB', sum(v for k, v in c.items() if not k[1] and k[2] and not k[3]), '!pred&TB', sum(v for k, v in c.items() if not k[1] and not k[2] and k[3]))


if __name__ == '__main__':
    main()
