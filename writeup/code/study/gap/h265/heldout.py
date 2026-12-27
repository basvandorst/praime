# P8, held out until the verdict was written and hashed.
import json, random
import numpy as np
from math import isqrt
res = {}

# (a) corrected identity on 200 random Y in [10^6, 2*10^6]
N = 2*10**6
spf = np.zeros(N+1, dtype=np.int32)
for p in range(2, isqrt(N)+1):
    if spf[p] == 0:
        spf[p*p::p] = np.where(spf[p*p::p] == 0, p, spf[p*p::p])
for p in range(2, N+1):
    if spf[p] == 0: spf[p] = p
spf = spf.tolist()

d = [0]*(N+1); oneodd=[0]*(N+1); one1=[0]*(N+1); one3=[0]*(N+1); sq4=[0]*(N+1)
for n in range(1, N+1):
    m = n; t = 1; ex = []
    while m > 1:
        p = spf[m]; c = 0
        while m % p == 0: m //= p; c += 1
        t *= (c+1); ex.append(c)
    d[n] = t
    odd = [c for c in ex if c % 2]
    if len(odd) == 1:
        oneodd[n] = 1
        if odd[0] % 4 == 1: one1[n] = 1
        else: one3[n] = 1
    if all(c % 2 == 0 for c in ex) and t % 4 == 1: sq4[n] = 1

def runsum(v):
    out = [0]*(N+1); s = 0
    for n in range(1, N+1):
        s += v[n]; out[n] = s
    return out
A = runsum(oneodd); B = runsum(one3); S4 = runsum(sq4)
T = [0]*(N+1); s = 0
for n in range(1, N+1):
    s += -(-d[n]//2); T[n] = s

random.seed(7)
Ys = [random.randrange(10**6, 2*10**6) for _ in range(200)]
fa = fb = 0
for Y in Ys:
    s_ = isqrt(Y)
    Dh = sum(Y//a for a in range(1, s_+1))
    if Dh - T[Y] != s_*(s_-1)//2: fa += 1
    if (T[Y] - A[Y] - B[Y] - S4[Y]) % 2 != 0: fb += 1
res['P8a_Dhalf_minus_T_failures'] = fa
res['P8b_corrected_identity_failures'] = fb
res['P8_sample'] = len(Ys)
# S4 characterisation: squares k^2 with d = 1 mod 4  <=>  omega(squarefree kernel of k) even
bad = 0; tot = 0
for k in range(1, isqrt(N)+1):
    m = k; ker = 0
    mm = k
    while mm > 1:
        p = spf[mm]
        while mm % p == 0: mm //= p
        ker += 1
    tot += 1
    if (sq4[k*k] == 1) != (ker % 2 == 0): bad += 1
res['S4_characterisation_failures'] = bad; res['S4_characterisation_tested'] = tot

# (c) P7 bit mean at Y = 10^10 over m >= sqrt(Y/10^7)
LIM = 10**7
sv = np.ones(LIM+1, dtype=bool); sv[:2] = False
for p in range(2, isqrt(LIM)+1):
    if sv[p]: sv[p*p::p] = False
primes = np.flatnonzero(sv).astype(np.int64); del sv
Y = 10**10
m0 = isqrt(Y//LIM) + 1
ms = np.arange(m0, isqrt(Y//2)+1, dtype=np.int64)
xs = Y // (ms*ms)
b = (np.searchsorted(primes, xs, side='right') % 2)
res['P8c_Y'] = Y; res['P8c_m_range'] = [int(m0), int(ms[-1])]; res['P8c_n_terms'] = int(len(b))
res['P8c_bit_mean'] = round(float(b.mean()), 4)
res['P8c_runs'] = int(np.sum(b[1:] != b[:-1]) + 1)
res['P8c_runs_expected'] = round(1 + (len(b)-1)/2, 1)
res['P8c_distinct_values'] = int(len(set(xs.tolist())))
print(json.dumps(res, indent=1))
json.dump(res, open('heldout.json','w'), indent=1)
