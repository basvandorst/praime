"""Measurement: complete family of odd squarefree conductors k with weight Phi(k/M), Phi(x) = x^4 exp(-x^2/2), M = P^u.
Primes p = 1 mod 4, p <= P.  S_k = sum_{p not | k} (p/k) (Jacobi).  Reports E[S_k^2]/E[N_k] and se, 4000 samples per u.
k sampled with density proportional to Phi(k/M) on odd squarefree integers: x = sqrt(chi2_5) (density x^4 e^{-x^2/2}), k = round(x M) made odd,
accepted if squarefree (sympy factorint).  P = 5e4.  Seed 7.  Written before the prediction was run; not to be tuned."""
import sys, math, numpy as np, gmpy2
from sympy import factorint
MEXP = int(sys.argv[1]) if len(sys.argv) > 1 else 4; SEED = int(sys.argv[2]) if len(sys.argv) > 2 else 7
rng = np.random.default_rng(SEED)

def primes_1mod4_upto(X):
    s = np.ones(X + 1, dtype=bool); s[:2] = False
    for i in range(2, int(X**0.5) + 1):
        if s[i]: s[i*i::i] = False
    p = np.nonzero(s)[0]; return p[(p % 4 == 1) & (p >= 5)]

def sample_k(M):
    while True:
        x = math.sqrt(rng.chisquare(MEXP + 1)); k = int(round(x * M)) | 1
        if k < 3: continue
        if all(e == 1 for e in factorint(k).values()): return k

def main(X, nk, us):
    Q = primes_1mod4_upto(X); N = len(Q); P = int(Q[-1]); Ql = [int(q) for q in Q]
    W2 = float((Q.astype(float) ** -0.5).sum()) ** 2
    print('P = %d, N = %d, lnP = %.3f, W^2/N = %.4f' % (P, N, math.log(P), W2 / N), flush=True)
    print('%5s %10s %8s %8s %8s' % ('u', 'E[S^2]/E[N_k]', 'se', 'Phi_eff', 'mean k/M'), flush=True)
    for u in us:
        M = P ** u; S2 = np.empty(nk); Nk = np.empty(nk); ks = np.empty(nk)
        for t in range(nk):
            k = sample_k(M); ks[t] = k / M
            s = 0; c = 0
            for q in Ql:
                if k % q: s += int(gmpy2.jacobi(q, k)); c += 1
            S2[t] = s * s; Nk[t] = c
        g = S2.mean() / Nk.mean(); se = S2.std() / math.sqrt(nk) / Nk.mean()
        print('%5.2f %10.4f %8.4f %8.3f %8.3f' % (u, g, se, (1 - g) * N / W2, ks.mean()), flush=True)

if __name__ == '__main__':
    us = [float(a) for a in sys.argv[3:]] or [1.2, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4, 2.8]
    print('window exponent m = %d, seed %d' % (MEXP, SEED))
    import os
    main(int(os.environ.get('ZSQ_P', 50000)), int(os.environ.get('ZSQ_NK', 4000)), us)
