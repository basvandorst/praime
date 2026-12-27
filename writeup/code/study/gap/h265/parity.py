# Idea 42, item 4: is there mod-2 structure in (pi(Y/m^2) mod 2) across m?
import json, random
import numpy as np
from math import isqrt

LIM = 10**8
sieve = np.ones(LIM+1, dtype=bool); sieve[:2] = False
for p in range(2, isqrt(LIM)+1):
    if sieve[p]: sieve[p*p::p] = False
primes = np.flatnonzero(sieve).astype(np.int64)
del sieve
NP = len(primes)

def pi_many(xs):
    return np.searchsorted(primes, np.asarray(xs, dtype=np.int64), side='right')

def bits(Y):
    ms = np.arange(1, isqrt(Y//2)+1, dtype=np.int64)
    xs = Y // (ms*ms)
    return ms, (pi_many(xs) % 2).astype(np.int8), pi_many(xs)

def stats(Y):
    ms, b, p = bits(Y)
    n = len(b)
    out = {'Y': int(Y), 'n_terms': int(n), 'bit_mean': float(b.mean())}
    # runs
    flips = int(np.sum(b[1:] != b[:-1]))
    out['runs'] = flips + 1; out['runs_expected'] = round(1 + (n-1)/2, 1)
    # autocorrelation of the centred bits, lags 1-3
    c = b.astype(float) - b.mean()
    out['autocorr'] = [round(float(np.dot(c[:n-k], c[k:])/np.dot(c, c)), 4) for k in (1,2,3)]
    # dyadic block means
    blk = {}
    lo = 1
    while lo <= n:
        hi = min(2*lo, n+1)
        blk[f'{lo}-{hi-1}'] = round(float(b[lo-1:hi-1].mean()), 4)
        lo *= 2
    out['dyadic_block_means'] = blk
    out['block_constant_beyond_size8'] = [k for k, v in blk.items()
         if (v in (0.0, 1.0)) and int(k.split('-')[1]) - int(k.split('-')[0]) >= 7]
    # congruence structure in m
    out['mean_by_m_mod'] = {str(q): [round(float(b[(ms % q) == r].mean()), 4) for r in range(q)]
                            for q in (2, 3, 4, 6)}
    # share of the sum above m = 1, and the total parity
    tot = int(p.sum())
    out['A(Y)'] = tot; out['pi(Y)'] = int(p[0])
    out['tail_share_m>=2'] = round((tot - int(p[0]))/tot, 4)
    out['A(Y) mod 2'] = tot % 2
    return out

res = {'main': stats(10**8)}
random.seed(42)
ctrl = [stats(random.randrange(9*10**7, 11*10**7)) for _ in range(20)]
res['control_bit_means'] = [c['bit_mean'] for c in ctrl]
res['control_bit_mean_avg'] = round(sum(c['bit_mean'] for c in ctrl)/len(ctrl), 4)
res['control_bit_mean_range'] = [round(min(c['bit_mean'] for c in ctrl), 4),
                                 round(max(c['bit_mean'] for c in ctrl), 4)]
res['control_runs_ratio'] = [round(c['runs']/c['runs_expected'], 4) for c in ctrl]
res['control_tail_share'] = [c['tail_share_m>=2'] for c in ctrl[:5]]
res['control_any_constant_block'] = [c['block_constant_beyond_size8'] for c in ctrl if c['block_constant_beyond_size8']]
print(json.dumps(res, indent=1)[:3000])
json.dump(res, open('parity.json','w'), indent=1)
