"""Check of round 187 on a sub-window: a_p by pari's ellcard (point count) against ellap, the Kronecker label against
the residue classes mod 11, and the P1 count in plain Python."""
import json, sys, math
from sympy import primerange
import cypari2
pari = cypari2.Pari(); E = pari.ellinit([0, -1, 1, -10, -20])
f = sys.argv[1] if len(sys.argv) > 1 else '../../data/study/r187_1e9.json'
d = json.load(open(f)); L0 = d['L0']; W = 10 ** 6
P = list(primerange(L0, L0 + W))
ap = [int(pari.ellap(E, p)) for p in P]
card = [int(pari.ellcard(E, p)) for p in P[:2000]]
print('(1) a_p = p + 1 - #E(F_p) by ellcard for the first 2000 primes: %s' % all(a == p + 1 - c for a, p, c in zip(ap, P, card)))
QR = {1, 3, 4, 5, 9}
kron = [int(pari.kronecker(-11, p)) for p in P]
print('(2) kronecker(-11, p) = +1 iff p mod 11 in {1,3,4,5,9}: %s' % all((k == 1) == (p % 11 in QR) for k, p in zip(kron, P)))
sel = [k == 1 for k in kron]; lab = [a % 2 == 0 for a in ap]
n1 = sum(sel); k1 = sum(l for l, s in zip(lab, sel) if s); p1 = k1 / n1
pairs = [(lab[i], lab[i + 1]) for i in range(len(P) - 1) if sel[i] and sel[i + 1]]
n = len(pairs); k = sum(a and b for a, b in pairs); e = n * p1 * p1
print('(3) sub-window [%d, %d): %d primes with (-11|p) = 1, a_p even for %.4f of them (1/3); P1: %d pairs, %d both even, expected %.1f, z %+.2f (round: z %+.2f)'
      % (L0, L0 + W, n1, p1, n, k, e, (k - e) / math.sqrt(e * (1 - p1 * p1)), d['11a1']['binary']['P1']['z']))
c = [a / (2 * math.sqrt(p)) for a, p in zip(ap, P)]; g = [P[i + 1] - P[i] for i in range(len(P) - 1)]
mc = sum(c[:-1]) / (len(c) - 1); mg = sum(g) / len(g)
r = sum((x - mc) * (y - mg) for x, y in zip(c[:-1], g)) / math.sqrt(sum((x - mc) ** 2 for x in c[:-1]) * sum((y - mg) ** 2 for y in g))
print('(4) Pearson r of the Sato-Tate value with the next gap in the sub-window: %+.5f (z %+.2f on %d; round: z %+.2f)' % (r, r * math.sqrt(len(g)), len(g), d['11a1']['C1_gap_after']['z']))
