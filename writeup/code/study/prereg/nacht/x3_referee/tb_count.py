import sys, random
from f2 import *


def is_tb(L, d, rng, N=40):
    dL = deriv2(L)
    a = (dL.bit_length() - 1) // 2
    kmax = 2 * a + 2
    c_odd = None
    got = 0
    tries = 0
    while got < N:
        tries += 1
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
        else:
            if c_odd is None:
                c_odd = e
            elif e != c_odd:
                return False
    return True


def main():
    seed = int(sys.argv[1])
    ds = [int(x) for x in sys.argv[2].split(',')]
    rng = random.Random(seed)
    for d in ds:
        tb_all = 0
        tb0 = 0
        tot = 0
        lst = []
        for low in range(1 << d):
            L = low | (1 << d)
            if not deriv2(L):
                continue
            if low & 1:
                continue
            tot += 1
            if is_tb(L, d, rng):
                tb0 += 1
                lst.append(L)
        print('d=%d seed=%d: L monic, L(0)=0, L\'!=0: %d; TB: %d' % (d, seed, tot, tb0), flush=True)
        with open('tb_list_d%d.txt' % d, 'w') as fh:
            for L in lst:
                fh.write(bin(L)[2:] + '\n')


main()
