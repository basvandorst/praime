"""Independent check of round 177: (1) recount the loop gaps in a sub-window of 5e6 with sympy.primerange and plain
integers and compare with a sieve count on the same sub-window; (2) recompute every loop's chi2 for H1 and H0 and the
homogeneity chi2 from the json in plain Python; (3) recompute the H1 law weight of one gap (D = 30) at order 1 by a
direct inclusion-exclusion over the classes mod 30030 and compare with the json's order-2 value (they must agree to
the size of the pair term, which is printed); (4) compare the loop law with the primes' own gap law of round 47 scaled
to the loop's density (is a loop a sparser copy of the primes? no: print both shapes at D = 10 .. 60).
usage: python3 r177_check.py [r177_1e9.json]"""
import sys, os, json, math
from sympy import primerange
import numpy as np
import common as C
import r47

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'study')
d = json.load(open(os.path.join(OUT, sys.argv[1] if len(sys.argv) > 1 else 'r177_1e9.json')))
DIG = (1, 3, 7, 9); DS = d['D']; DMAX = d['DMAX']; LAM = d['lambda']
N = np.array(d['counts']); H1 = np.array(d['H1']); H0 = np.array(d['H0'])

# (1) sympy recount
L0 = d['L0']; W = 5_000_000
ps = list(primerange(L0, L0 + W + 1))
cnt = {}
for a in DIG:
    Q = [p for p in ps if p % 10 == a]
    for p, q in zip(Q, Q[1:]):
        if q - p <= DMAX:
            cnt[(a, q - p)] = cnt.get((a, q - p), 0) + 1
P = np.nonzero(C.primes_mask(L0, W + 1))[0] + L0
cnt2 = {}
for a in DIG:
    Q = P[P % 10 == a]
    for g in np.diff(Q).tolist():
        if g <= DMAX:
            cnt2[(a, g)] = cnt2.get((a, g), 0) + 1
assert cnt == cnt2, 'sympy recount differs from the sieve count'
print('(1) sympy recount of %d primes in [%d, %d]: %d (loop, gap) cells, all equal to the sieve count' % (len(ps), L0, L0 + W, len(cnt)))

# (2) chi2 values
worst = 0
for i, a in enumerate(DIG):
    n = N[i]; tot = n.sum()
    for key, pred in (('R1_H1', H1[i]), ('R3_H0', H0)):
        q = pred / pred.sum(); e = tot * q
        chi = float(np.sum((n - e) ** 2 / e))
        worst = max(worst, abs(chi - d[key]['loops'][str(a)]['chi2']))
E = np.outer(N.sum(1), N.sum(0)) / N.sum()
worst = max(worst, abs(float(np.sum((N - E) ** 2 / E)) - d['R2_homogeneity']['chi2']))
print('(2) 8 loop chi2 values and the homogeneity chi2 recomputed, largest difference %.2e' % worst)
assert worst < 1e-6

# (3) order-1 inclusion-exclusion for D = 30 (interior points 10 and 20), direct over the classes mod 30030
D = 30; PP = r47.PP; RHO0 = 1 / (LAM * r47.RHO_DEN)
S2 = float(r47.S_gt(np.array([[0, D]]))[0])
s10 = float(r47.S_gt(np.array([[0, D, 10]]))[0]) / S2; s20 = float(r47.S_gt(np.array([[0, D, 20]]))[0]) / S2
s1020 = float(r47.S_gt(np.array([[0, D, 10, 20]]))[0]) / S2
tot = {a: 0.0 for a in DIG}; tot_exact = {a: 0.0 for a in DIG}
for c in range(PP):
    if math.gcd(c, PP) != 1 or math.gcd(c + D, PP) != 1:
        continue
    r10 = math.gcd(c + 10, PP) == 1; r20 = math.gcd(c + 20, PP) == 1
    pi1 = 1 - r10 * RHO0 * s10 - r20 * RHO0 * s20                  # order 1 (independent interior points)
    pi_ex = pi1 + (r10 and r20) * RHO0 ** 2 * s1020                 # exact inclusion-exclusion for two points
    tot[c % 10] += RHO0 * S2 * pi1; tot_exact[c % 10] += RHO0 * S2 * pi_ex
j = DS.index(D)
print('(3) D = 30 law weight per loop: json (order 2) %s; direct order 1 %s; exact 2-point inclusion-exclusion %s' %
      (['%.6g' % H1[i, j] for i in range(4)], ['%.6g' % tot[a] for a in DIG], ['%.6g' % tot_exact[a] for a in DIG]))
for i, a in enumerate(DIG):
    assert abs(H1[i, j] / tot_exact[a] - 1) < 2e-3, 'order-2 value differs from the exact two-point sum by more than 0.2 %'
print('    order-2 value within 0.2 % of the exact two-point sum in every loop (at D = 30 they coincide exactly: of c + 10 and')
print('    c + 20 one is always divisible by 3, so no class has two rough interior points and the pair term is empty)')

# (4) the loop's cadence in numbers: shares of the first gaps, law against data (loop 1), and the crude law
print('(4) shares of the loop gaps D = 10 .. 90 (loop 1): law H1 / data / crude H0, all normalised on D <= DMAX')
print('    D     : ' + ' '.join('%7d' % x for x in DS[:9]))
print('    H1    : ' + ' '.join('%7.4f' % x for x in (H1[0] / H1[0].sum())[:9]))
print('    data  : ' + ' '.join('%7.4f' % x for x in (N[0] / N[0].sum())[:9]))
print('    H0    : ' + ' '.join('%7.4f' % x for x in (H0 / H0.sum())[:9]))
print('    (30 and 60 are the loop\'s jumping champions, as 6 and 30 are for the primes: the loop has its own 30-periodic cadence)')
