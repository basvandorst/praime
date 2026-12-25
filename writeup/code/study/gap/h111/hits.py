#!/usr/bin/env python3
"""Hits of a lattice coset on the staircase: N = #{x in [X,2X] : floor(Y/x) = alpha*x + beta + delta (mod p), |delta|<=tau}.
Part A (brief): fixed Y, p in list, alpha = 0 and random, 20 random beta: mean/max vs (2tau+1)X/p.
Part B: adversary: max over all (alpha, beta) in Z_p^2 for p <= 1009 (g = 1 cosets), tau = 0 and tau = 2.
Part C: average over random Y in [Y0, 2Y0]: mean and variance of N for fixed coset.
usage: hits.py Y out.json
"""
import sys, json, math
import numpy as np
rng = np.random.default_rng(11)
Y = int(float(sys.argv[1])); out = sys.argv[2]
X = int(round(Y ** (1/3))); xs = np.arange(X, 2*X + 1, dtype=np.int64)
fl = Y // xs
res = {'Y': Y, 'X': X, 'ncol': int(len(xs)), 'A': {}, 'B': {}, 'C': {}}
def hits(fl, xs, p, alpha, beta, tau):
    d = (fl - alpha * xs - beta) % p
    return int(np.sum((d <= tau) | (d >= p - tau)))
for p in [7, 31, 101, 1009, 10007]:
    for tau in [0, 2]:
        row = {}
        for aname, alphas in [('alpha0', [0]*20), ('alpharand', list(rng.integers(0, p, 20)))]:
            betas = rng.integers(0, p, 20)
            hs = [hits(fl, xs, p, int(a), int(b), tau) for a, b in zip(alphas, betas)]
            row[aname] = {'mean': float(np.mean(hs)), 'max': int(max(hs)), 'min': int(min(hs)),
                          'expected': (2*tau+1) * len(xs) / p}
        res['A'][f'p{p}_tau{tau}'] = row
# Part B: full adversary over (alpha, beta) for p <= 1009
for p in [7, 31, 101, 1009]:
    for tau in [0, 2]:
        best = 0; arg = None
        r = fl % p
        for alpha in range(p):
            d = (r - (alpha * xs) % p) % p
            cnt = np.bincount(d, minlength=p)
            # window of width 2tau+1 around beta: circular sum
            if tau == 0:
                w = cnt
            else:
                w = sum(np.roll(cnt, k) for k in range(-tau, tau+1))
            m = int(w.max())
            if m > best:
                best = m; arg = (alpha, int(w.argmax()))
        res['B'][f'p{p}_tau{tau}'] = {'max_over_alpha_beta': best, 'arg': arg, 'expected': (2*tau+1)*len(xs)/p,
                                      'ratio': best / ((2*tau+1)*len(xs)/p)}
# Part C: average over Y' in [Y, 2Y]: fixed coset alpha=0,beta=0 and alpha=3,beta=5; 400 random Y'
for p in [31, 1009, 10007]:
    for (alpha, beta) in [(0, 0), (3, 5)]:
        Ns = []
        for Yp in rng.integers(Y, 2*Y, 400):
            flp = int(Yp) // xs
            Ns.append(hits(flp, xs, p, alpha, beta, 0))
        Ns = np.array(Ns, dtype=float)
        res['C'][f'p{p}_a{alpha}_b{beta}'] = {'mean': float(Ns.mean()), 'var': float(Ns.var()), 'max': int(Ns.max()),
                                              'expected_mean': len(xs)/p, 'var_over_mean': float(Ns.var()/max(Ns.mean(),1e-9))}
json.dump(res, open(out, 'w'), indent=1)
print(json.dumps(res['B'], indent=0)[:1500])
for k, v in res['C'].items(): print(k, v)
