import sys, random, itertools
from fq import *
from core import *


def all_monic(K, k):
    for code in range(K.q ** k):
        f = []
        c = code
        for _ in range(k):
            f.append(c % K.q)
            c //= K.q
        f.append(1)
        yield f


def t1_example():
    K = Field(1)
    L = [0, 0, 0, 1]
    F = [1, 1]
    e = lam(K, compose(K, F, L)) * lam(K, F) ** 3
    print('T1 literal: L=x^3 over F_2, F=t+1: eps =', e, '(B = 1 has no poles, literal Theorem 1 predicts +1)')


def gl_test(seed):
    rng = random.Random(seed)
    for r in (1, 2, 3):
        K = Field(r)
        n = bad = add_bad = 0
        for _ in range({1: 60, 2: 40, 3: 30}[r]):
            d = rng.choice([2, 4, 6, 8, 10, 12] if r < 3 else [2, 4, 6, 8])
            L = [rng.randrange(K.q) if (i % 2 == 0) else 0 for i in range(d)] + [1]
            L[1] = rng.randrange(1, K.q)
            lL = lam(K, L)
            lsh = [lam(K, padd(L, [c])) for c in range(K.q)]
            for x in range(K.q):
                for y in range(K.q):
                    if lL * lsh[x] * lL * lsh[y] != lL * lsh[x ^ y]:
                        add_bad += 1
            for _ in range(8):
                k = rng.randint(1, 5)
                F = rand_poly(K, rng, k)
                v = lam(K, compose(K, F, L))
                p = lL ** (k + 1) * lsh[F[k - 1]]
                n += 1
                bad += v != p
            if d == 2:
                b1 = K.inv[K.mul[L[1]][L[1]]]
                for c in range(K.q):
                    if (lL * lsh[c] == -1) != bool(K.tr[K.mul[b1][c]]):
                        add_bad += 1
        print('GL_%d seed %d: %d F tested, %d mismatches; additive-character / d=2 b1 violations %d' % (K.q, seed, n, bad, add_bad))


def al_test(seed):
    rng = random.Random(seed)
    for r, es in ((1, [3, 4]), (2, [3, 4]), (3, [3])):
        K = Field(r)
        for e in es + [2]:
            n = neg = 0
            for _ in range(25 if e < 4 else 8):
                L = [0] * ((1 << e) + 1)
                for i in range(e + 1):
                    L[1 << i] = rng.randrange(K.q)
                L[1] = rng.randrange(1, K.q)
                L[1 << e] = rng.randrange(1, K.q)
                L[0] = rng.randrange(K.q)
                for _ in range(4 if e < 4 else 2):
                    k = rng.randint(1, 3 if e < 4 else 2)
                    F = rand_poly(K, rng, k)
                    if rng.random() < 0.3:
                        F = pmul(K, F, F)
                    n += 1
                    neg += lam(K, compose(K, F, L)) == -1
            print('AL q=%d e=%d (deg %d): %d cases, lambda=-1 in %d' % (K.q, e, 1 << e, n, neg))


def tb_binomials(seed):
    rng = random.Random(seed)
    K = Field(1)
    irr = irreducibles(K, 8)
    out = []
    for n in range(3, 14):
        for t in range(1, n):
            from math import gcd
            if gcd(n, t) != 1 or t == 2 or n - t == 2:
                continue
            L = [0] * (n + 1)
            L[n] = 1
            L[t] = 1
            if not pderiv(L):
                continue
            C = Comp(K, L, irr)
            vals = {}
            ok = True
            for k in range(1, 8):
                for F in all_monic(K, k):
                    if not C.coprime(F):
                        continue
                    e = C.eps(F)
                    vals.setdefault(k, set()).add(e)
            tb = all(len(s) == 1 for s in vals.values())
            out.append((n, t, tb))
    print('binomials x^n + x^t over F_2 (gcd 1, t,n-t != 2), TB on all F deg<=7:', ' '.join('%d,%d:%s' % (n, t, 'TB' if tb else 'NOT') for n, t, tb in out))


if __name__ == '__main__':
    t1_example()
    gl_test(int(sys.argv[1]))
    al_test(int(sys.argv[1]) + 1)
    tb_binomials(int(sys.argv[1]) + 2)
