# Identity 1: #{prime powers in class c} ≡ (1/3) sum_{f in c} 3^omega(f) (mod 3), and sum 3^omega ≡ 3·PP (mod 9).
# Identity 2: 3^omega(f) = #{ordered pairwise-coprime triples (a,b,d) with abd = f}: checked via omega directly
#             (the triple count is the Dirichlet-series identity prod_p (1 + 3T/(1-T)); checked numerically below by
#             enumerating coprime triples for small n).
# Uniform fibres: for degree triples with some degree >= m, the class distribution of abd is uniform (q^(n-m) each).
import sys, itertools
from collections import Counter
from lib8 import *

def gcd_is_one(a, b, q):
    # polynomial gcd over F_q via Euclid on tuples
    def mod(f, g):
        f = list(f); dg = len(g) - 1; inv = pow(g[-1], q - 2, q) if q > 2 else 1
        for i in range(len(f) - 1, dg - 1, -1):
            c = (f[i] * inv) % q
            if c:
                for j, y in enumerate(g): f[i - dg + j] = (f[i - dg + j] - c * y) % q
        f = f[:dg]
        while f and f[-1] == 0: f.pop()
        return tuple(f)
    while b:
        a, b = b, mod(a, b)
    return len(a) == 1

tot_checks = 0; fails = 0
for q, N in ((2, 8), (3, 6)):
    irr = irreducibles(q, N)
    for n in range(2, N + 1):
        fs = list(monics(q, n))
        om = {f: omega(f, q, irr) for f in fs}
        # identity 2 at small n: coprime triple count equals 3^omega
        if n <= 5:
            trip = Counter()
            for ja in range(n + 1):
                for jb in range(n + 1 - ja):
                    jd = n - ja - jb
                    for a in monics(q, ja):
                        for b in monics(q, jb):
                            if not gcd_is_one(a, b, q): continue
                            for d in monics(q, jd):
                                if gcd_is_one(a, d, q) and gcd_is_one(b, d, q):
                                    trip[mul(mul(a, b, q), d, q)] += 1
            for f in fs:
                tot_checks += 1
                if trip[f] != 3 ** om[f]: fails += 1
        for m in range(1, n + 1):
            S = Counter(); PP = Counter()
            for f in fs:
                c = cls(f, m); S[c] += 3 ** om[f]; PP[c] += (om[f] == 1)
            for c in all_classes(q, m):
                tot_checks += 1
                if (S[c] - 3 * PP[c]) % 9 != 0: fails += 1
            # uniform fibres
            D = triple_counts(q, n, m)
            for ja in range(n + 1):
                for jb in range(n + 1 - ja):
                    jd = n - ja - jb
                    if max(ja, jb, jd) >= m:
                        Dt = triple_counts(q, n, m, degsets={(ja, jb, jd)})
                        vals = set(Dt[c] for c in all_classes(q, m))
                        tot_checks += 1
                        if vals != {q ** (n - m)}: fails += 1
print("checks", tot_checks, "failures", fails)
