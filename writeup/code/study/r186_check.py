"""Check of round 186 on a sub-window with sympy and plain integers: the labels, the density, and the P1 count."""
import json, sys, math
from sympy import primerange
f = sys.argv[1] if len(sys.argv) > 1 else '../../data/study/r186_1e9.json'
d = json.load(open(f)); L0 = d['L0']; W = 2 * 10 ** 6
P = list(primerange(L0, L0 + W))
one = [p % 3 == 1 for p in P]
chi = [p % 3 == 1 and pow(10, (p - 1) // 3, p) == 1 for p in P]
n1 = sum(one); k1 = sum(chi)
print('(1) sub-window [%d, %d): %d primes, %d are 1 mod 3, 10 a cube for %d of them (%.4f; Chebotarev 1/3, round value %.5f)'
      % (L0, L0 + W, len(P), n1, k1, k1 / n1, d['cubic10']['density']))
print('(2) the label is Euler\'s criterion: 10^((p-1)/3) = 1 mod p iff 10 is a cube mod p, for p = 1 mod 3 (a theorem; the subgroup of cubes has index 3)')
pairs = [(chi[i], chi[i + 1]) for i in range(len(P) - 1) if one[i] and one[i + 1]]
n = len(pairs); k = sum(a and b for a, b in pairs); p1 = k1 / n1; e = n * p1 * p1
print('(3) P1 in the sub-window: %d consecutive pairs both 1 mod 3, %d both labelled, expected %.1f, z %+.2f (round: z %+.2f on %d pairs)'
      % (n, k, e, (k - e) / math.sqrt(e * (1 - p1 * p1)), d['cubic10']['P1']['z'], d['cubic10']['P1']['pairs']))
# the positive control's mechanism: 10 is a square mod p iff p mod 40 in {1, 3, 9, 13, 27, 31, 37, 39}
ok = all((pow(10, (p - 1) // 2, p) == 1) == (p % 40 in (1, 3, 9, 13, 27, 31, 37, 39)) for p in P)
print('(4) quadratic label is the congruence p mod 40 in {1,3,9,13,27,31,37,39}: %s' % ok)
