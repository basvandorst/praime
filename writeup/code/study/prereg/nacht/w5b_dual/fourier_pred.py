import math, sys, glob, re
from ana2 import load2, raw_indep
PAIRS = [(3, 7), (5, 7), (7, 7), (7, 11), (7, 13), (11, 11), (13, 13), (31, 31), (127, 11), (127, 13), (73, 73), (19, 19), (37, 37), (41, 41), (47, 47), (59, 59), (61, 61), (67, 67), (97, 97), (103, 103), (109, 109)]
def pmod(a, g):
    dg = g.bit_length() - 1
    while a and a.bit_length() - 1 >= dg:
        a ^= g << (a.bit_length() - 1 - dg)
    return a
def phi(q, g, L):
    k = L - 1
    dg = g.bit_length() - 1
    tp = [pmod(1 << i, g) for i in range(k + 1)]
    cs = {}
    for lam in range(1, 1 << dg):
        cs[lam] = [bin(tp[i] & lam).count('1') & 1 for i in range(k + 1)]
    tot = 0.0
    for a in range(1, q):
        th = [math.pi * (a * pow(2, i, q) % q) / q for i in range(k + 1)]
        cc = [abs(math.cos(t)) for t in th]; ss = [abs(math.sin(t)) for t in th]
        for lam in range(1, 1 << dg):
            c = cs[lam]
            lg = 0.0
            for i in range(1, k):
                v = ss[i] if c[i] else cc[i]
                if v < 1e-12: lg = -1e9; break
                lg += math.log(v)
            tot += math.exp(2 * lg)
    d = dg
    kappa = (q / (q - 1)) ** 2 * (2 ** d / (2 ** d - 1)) ** 2
    return tot, kappa
if __name__ == '__main__':
    for f in sys.argv[1:]:
        d = load2(f)
        L = d['L']
        for q, g in PAIRS:
            c, n = raw_indep(d, (q, g))
            ph, ka = phi(q, g, L)
            pred = ka * d['D'] * ph
            print('L %d %-10s raw-dof %9.1f  pred %9.1f  noise %.1f' % (L, (q, g), c - n, pred, math.sqrt(2 * n)))
