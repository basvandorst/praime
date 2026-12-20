import random
import sys


def gmul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
        if a & 0x100:
            a ^= 0x11b
    return r


T = 6


def smul(x, y):
    z = [0] * T
    for i, a in enumerate(x):
        if a:
            for j in range(T - i):
                z[i + j] ^= gmul(a, y[j])
    return z


def sadd(*xs):
    z = [0] * T
    for x in xs:
        for i in range(T):
            z[i] ^= x[i]
    return z


def scal(c, x):
    return [gmul(c, a) for a in x]


def power_sums(p, n, top):
    s = [[0] * T for _ in range(top + 1)]
    s[0] = [0] * T
    s[1] = p
    s[2] = smul(p, p)
    for j in range(3, top + 1):
        s[j] = sadd(smul(p, s[j - 1]), smul(n, s[j - 2]))
    return s


def run(seed, trials):
    rng = random.Random(seed)
    bad = 0
    K = 8
    for _ in range(trials):
        c = [1, rng.randrange(1, 256)] + [rng.randrange(256) for _ in range(K)]
        n = [0, 1] + [0] * (T - 2)
        p = scal(c[1], n)
        for _ in range(T + 2):
            t = [[0] * T for _ in range(K + 4)]
            t[1] = [1] + [0] * (T - 1)
            t[2] = p
            for j in range(3, K + 4):
                t[j] = sadd(smul(p, t[j - 1]), smul(n, t[j - 2]))
            q = [0] * T
            for k in range(1, K):
                if k + 2 < K + 4:
                    q = sadd(q, scal(c[k], t[k + 2]))
            p = q
        s = power_sums(p, n, K + 4)
        chk = [0] * T
        for k in range(0, K):
            chk = sadd(chk, scal(c[k], s[k + 2]))
        nv = [0] * T
        npow = [1] + [0] * (T - 1)
        for i in range(K):
            nv = sadd(nv, scal(gmul(c[i], c[i]), npow))
            for j in range(i + 1, K):
                nv = sadd(nv, scal(gmul(c[i], c[j]), smul(npow, s[j - i])))
            npow = smul(npow, n)
        c14 = gmul(gmul(c[1], c[1]), gmul(c[1], c[1]))
        ok = nv[0] == 1 and nv[1] == 0 and nv[2] == gmul(c[2], c[2]) ^ c14 and all(v == 0 for v in chk[:T - 1])
        bad += not ok
    print("seed", seed, "trials", trials, "failures", bad)


run(int(sys.argv[1]), int(sys.argv[2]))
