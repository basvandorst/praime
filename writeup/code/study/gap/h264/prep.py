"""prep.py A W step tag -- sample primes of [A, A+W) with their gaps and z-rough ranks.
Segmented sieve, no prime data stored beyond the subsample.  All counts exact integers.
Targets follow gap/a2/lib.py ranks(): K_z = #{z-rough integers in (p, p_next]}.
Writes <tag>_prep.npz: p, g, gprev, K2, K31, and the exact total prime count of the span.
"""
import sys, math, time
import numpy as np

A, W, STEP, TAG = int(float(sys.argv[1])), int(float(sys.argv[2])), int(sys.argv[3]), sys.argv[4]
SEG = 10 ** 7
Z31 = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31]
t0 = time.time()

lim = int(math.isqrt(A + W)) + 2
s = np.ones(lim, bool); s[:2] = False
for i in range(2, int(lim ** 0.5) + 1):
    if s[i]:
        s[i * i::i] = False
base = np.nonzero(s)[0].astype(np.int64)
print('base primes to %d: %d  (%.1fs)' % (lim, len(base), time.time() - t0), flush=True)

P, G, GP, K2, K31 = [], [], [], [], []
total = 0
for S in range(A, A + W, SEG):
    n = min(SEG, A + W - S)
    seg = np.ones(n, bool)
    for q in base:
        q = int(q)
        st = (-S) % q
        if S + st == q:            # q itself is not composite
            st += q
        seg[st::q] = False
    idx = np.nonzero(seg)[0]
    total += len(idx)
    r2 = np.ones(n, bool); r2[(-S) % 2::2] = False
    r31 = r2.copy()
    for q in Z31[1:]:
        r31[(-S) % q::q] = False
    c2 = np.cumsum(r2, dtype=np.int64)
    c31 = np.cumsum(r31, dtype=np.int64)
    j = np.arange(1, len(idx) - 1, STEP)          # need j-1 and j+1 inside the segment
    i0, ip, im = idx[j], idx[j + 1], idx[j - 1]
    P.append(S + i0); G.append(ip - i0); GP.append(i0 - im)
    K2.append(c2[ip] - c2[i0]); K31.append(c31[ip] - c31[i0])
    del seg, r2, r31, c2, c31
P = np.concatenate(P); G = np.concatenate(G); GP = np.concatenate(GP)
K2 = np.concatenate(K2); K31 = np.concatenate(K31)
assert P.dtype == np.int64 and (G > 0).all() and (K31 >= 1).all()
np.savez_compressed(TAG + '_prep.npz', p=P, g=G, gprev=GP, K2=K2, K31=K31,
                    span=np.array([A, W, STEP, total], dtype=np.int64))
print('span [%d, %d)  primes %d  sampled %d  mean gap %.4f  mean K31 %.4f  (%.1fs)'
      % (A, A + W, total, len(P), G.mean(), K31.mean(), time.time() - t0))
