#!/usr/bin/env python3
"""Referee measurement on cell [1600000, 1800000): V_1, V_3 (all odd squarefree k in [0.95, 1.05] x_c, stride 2),
16-group prime bootstrap; also E[C_k]/P directly (Goldbach pairs) and the k mod 8 split. Own code."""
import sys, json, math
import numpy as np
import gmpy2

X1, X2 = 1600000, 1800000
XC = 1700000.0
RLO, RHI = 0.95, 1.05
STRIDE = int(sys.argv[1]) if len(sys.argv) > 1 else 2

def sieve(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i*i::i] = False
    return s
isp = sieve(X2 + 10)
pr = np.nonzero(isp[X1:X2])[0] + X1
pr = pr[pr % 4 == 1]
P = len(pr)
kmin, kmax = int(RLO * XC), int(RHI * XC)
sqf = np.ones(kmax + 1, dtype=bool)
for q in range(2, int(kmax ** 0.5) + 1):
    if isp[q]: sqf[q*q::q*q] = False
ks = np.arange(kmin | 1, kmax + 1, 2); ks = ks[sqf[ks]][::STRIDE]
print('P', P, 'moduli', len(ks), flush=True)

# Legendre/Jacobi column sums via gmpy2 (exact)
prl = [int(p) for p in pr]
S = np.zeros(len(ks));
G = 16
grp = np.arange(P) % G       # 16 interleaved prime groups
Sg = np.zeros((len(ks), G))
for i, k in enumerate(ks):
    k = int(k)
    js = np.fromiter((gmpy2.jacobi(p, k) for p in prl), dtype=np.int8, count=P)
    S[i] = js.sum()
    for g in range(G): Sg[i, g] = js[grp == g].sum()
    if i % 2000 == 0: print('  ', i, len(ks), flush=True)

def V_of(mask):
    """V = E_k[(S^2 - P)/P] over moduli in mask; bootstrap over the 16 prime groups (delete-one jackknife on groups)."""
    s = S[mask]; v = np.mean((s*s - P) / P)
    # jackknife over prime groups
    vals = []
    for g in range(G):
        keep = grp != g; Pg = keep.sum()
        sg = s - Sg[mask, g]
        vals.append(np.mean((sg*sg - Pg) / Pg))
    vals = np.array(vals); se = math.sqrt((G - 1) / G * np.sum((vals - vals.mean()) ** 2))
    kse = np.std((s*s - P) / P) / math.sqrt(len(s))
    return float(v), float(se), float(kse)

out = {'P': int(P), 'nk': len(ks)}
for name, mask in [('V1', ks % 4 == 1), ('V3', ks % 4 == 3), ('V_1mod8', ks % 8 == 1), ('V_5mod8', ks % 8 == 5), ('V_3mod8', ks % 8 == 3), ('V_7mod8', ks % 8 == 7)]:
    v, se, kse = V_of(mask); out[name] = [v, se, kse]
    print('%s = %.4f  (boot se %.4f, k-se %.4f, n=%d)' % (name, v, se, kse, mask.sum()), flush=True)

# direct Goldbach pairs C_k = #{(p,p') in cell, p + p' = 2k} (ordered, p != p' allowed both orders; p = p' counted once)
pset = np.zeros(X2 + 1, dtype=bool); pset[pr] = True
C = np.zeros(len(ks))
for i, k in enumerate(ks):
    k = int(k); lo, hi = max(X1, 2*k - X2 + 1), min(X2, 2*k - X1)
    if hi <= lo: continue
    a = np.arange(lo, hi); C[i] = np.sum(pset[a] & pset[2*k - a])
for name, mask in [('EC_over_P_1', ks % 4 == 1), ('EC_over_P_3', ks % 4 == 3)]:
    out[name] = float(np.mean(C[mask]) / P); print(name, '%.4f' % out[name])
# square-shift own term (10a): N1(k) = #{p in cell: p - k = +-m^2}, own_1 = E[N1^2 - N1]/P over class-1 k
isq = np.zeros(X2 + 1, dtype=bool)
for s_ in range(0, int(math.isqrt(X2)) + 1): isq[s_*s_] = True
N1 = np.zeros(len(ks))
for i, k in enumerate(ks):
    k = int(k)
    if k % 4 != 1: continue
    d = np.abs(pr - k); N1[i] = np.sum(isq[d])
m1 = ks % 4 == 1
out['own_1'] = float(np.mean(N1[m1]**2 - N1[m1]) / P); out['EN1'] = float(np.mean(N1[m1]))
print('own_1 = %.4f, E N1 = %.2f' % (out['own_1'], out['EN1']))
json.dump(out, open('measure_s%d.json' % STRIDE, 'w'), indent=1)
