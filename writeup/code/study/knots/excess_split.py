# Direct-side split of the exact pair sum at small P: Num = sum_a mu(a) sum_{b odd nonsquare} Phi(a^2 b / M) R(b), R0(b) = (sum_p (b/p))^2 - N_b, unweighted (fixed 07:40).
# Reports Num/Den by (a, b-range) in kernel units (W^2/N), and the kernel prediction, to locate the P-independent excess at u = 1.2.
import sys, math, numpy as np; from sympy import mobius
P0 = int(sys.argv[1]); us = [float(x) for x in sys.argv[2:]]
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
Q = np.nonzero(s)[0]; Q = Q[Q % 4 == 1]; N = len(Q); P = int(Q[-1]); W2 = (Q**-0.5).sum()**2 - (1.0 / Q).sum()
F0 = 3 * math.sqrt(2 * math.pi)
tabs = [(-np.ones(p, dtype=np.int8)) for p in Q]
for t, p in zip(tabs, Q): t[0] = 0; t[(np.arange(1, p) ** 2) % p] = 1
for u in us:
    M = P ** u; BMAX = int(7.5 * M) + 1
    b = np.arange(1, BMAX, 2); S = np.zeros(len(b)); sig = np.zeros(len(b))
    for p, t in zip(Q, tabs):
        v = t[b % p].astype(float); S += v; sig += (v != 0)
    R = S * S - sig; issq = np.array([math.isqrt(int(x))**2 == x for x in b])
    Den = N * 4 / math.pi**2 * M * F0 / 2
    ranges = [(1, 30), (30, P), (P, 10 * P), (10 * P, BMAX)]
    print('P = %d (N = %d), u = %.1f, M = %.0f: contributions to (1-g) N/W^2 by a and b-range (b nonsquare; squares separately)' % (P, N, u, M))
    tot = 0.0; row = {}
    for a in range(1, int(math.sqrt(BMAX)) + 2, 2):
        mu = int(mobius(a))
        if mu == 0: continue
        w = (a * a * b / M) ** 4 * np.exp(-(a * a * b / M) ** 2 / 2)
        vals = []
        for lo, hi in ranges:
            m = (b >= lo) & (b < hi) & ~issq; vals.append(-mu * (w[m] * R[m]).sum() / Den / (W2 / N))
        sqv = -mu * (w[issq] * R[issq]).sum() / Den / (W2 / N)
        if abs(sum(vals)) + abs(sqv) > 1e-4: print('   a = %2d (mu = %+d): b<30: %+.4f  30<=b<P: %+.4f  P<=b<10P: %+.4f  b>=10P: %+.4f  | squares: %+.4f' % (a, mu, *vals, sqv))
        tot += sum(vals) + sqv
    print('   total (1-g) N/W^2 = %.4f' % tot, flush=True)
