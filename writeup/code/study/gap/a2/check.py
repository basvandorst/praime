"""check.py: independent recomputation (sympy primes, plain integers, math.gcd; no lib import)."""
import math, json, random
from collections import Counter
import numpy as np
from sympy import primerange, prevprime, nextprime
def rank(p, q, P):          # number of integers in (p, q] coprime to P
    return sum(1 for n in range(p + 1, q + 1) if math.gcd(n, P) == 1)
P7, P31 = 210, 200560490130
for tag, a, w in (('f6e6', 6000000, 20000), ('f2e9', 2000000000, 20000)):
    Z = np.load('real_%s.npz' % tag); R = json.load(open('real_%s.json' % tag))
    ps = list(primerange(a, a + w))
    bad = 0
    for i, p in enumerate(ps):
        q, r = int(nextprime(p)), int(prevprime(p))
        row = (p, q - p, p - r, rank(p, q, P7), rank(p, q, P31))
        got = (int(Z['p'][i]), int(Z['g'][i]), int(Z['gprev'][i]), int(Z['K7'][i]), int(Z['K31'][i]))
        bad += row != got
    print(tag, 'subsample primes', len(ps), 'rows differing from run.py:', bad)
    # headline numbers from the stored arrays with plain arithmetic
    g = [int(v) for v in Z['g']]; N = len(g)
    H = -sum(c / N * math.log2(c / N) for c in Counter(g).values())
    b = a + (200000 if a < 1e9 else 2000000); x = (a + b) / 2
    # own density: Simpson integral of 1/ln t
    n = 1000; h = (b - a) / n
    li = sum((1 if k in (0, n) else 4 if k % 2 else 2) / math.log(a + k * h) for k in range(n + 1)) * h / 3
    for z, prs, key in ((7, [2, 3, 5, 7], 'K7'), (31, [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31], 'K31')):
        s = li / (b - a) / math.prod(1 - 1 / l for l in prs)
        Lm = sum(-math.log2(s) - (int(k) - 1) * math.log2(1 - s) for k in Z[key]) / N
        Rp = (-s * math.log2(s) - (1 - s) * math.log2(1 - s)) / s
        c = R['curve'][str(z)]
        print('   z=%d s %.5f (run %.5f)  L %.4f (run %.4f)  R %.4f (run %.4f)' % (z, s, c['s'], Lm, c['L_meas'], Rp, c['R_pred']))
    print('   N %d (run %d)  H(g) %.4f (run %.4f)' % (N, R['N'], H, R['H_g_plugin']))
    # independent gain estimate: previous gap (min 20) for K31 and for g/2, own split, plain dict tables
    random.seed(7); idx = list(range(N)); random.shuffle(idx); tr, te = idx[:N // 2], idx[N // 2:]
    def gain(K, F):
        cap = sorted(K)[int(0.99 * N)] + 1; K = [min(k, cap) for k in K]; nk = cap + 1
        cm = Counter(K[i] for i in tr); cf = Counter((F[i], K[i]) for i in tr); nf = Counter(F[i] for i in tr)
        pm = lambda k: (cm[k] + 0.5) / (len(tr) + 0.5 * nk)
        return sum(math.log2(((cf[(F[i], K[i])] + 20 * pm(K[i])) / (nf[F[i]] + 20)) / pm(K[i])) for i in te) / len(te)
    F = [min(int(v), 20) for v in Z['gprev']]
    Fs = F[:]; random.shuffle(Fs)
    for name, K in (('K_2 = g/2', [v // 2 for v in g]), ('K_31', [int(v) for v in Z['K31']])):
        print('   gprev_min20 on %-9s gain %+.5f  shuffled %+.5f  excess %+.5f' % (name, gain(K, F), gain(K, Fs), gain(K, F) - gain(K, Fs)))
