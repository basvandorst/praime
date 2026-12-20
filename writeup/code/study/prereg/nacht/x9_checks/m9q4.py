import json
import random
import sys
from f4c import *

seed = int(sys.argv[1])
K = int(sys.argv[2])
per = int(sys.argv[4])
rng = random.Random(seed)
allp = {k: list(monics(k)) for k in range(K + 1)}
irr = [P for k in range(1, K + 1) for P in allp[k] if gcd4(P, deriv4(P)) == ONE and count_sf4(P) == 1]
spf = {}
for P in irr:
    for k in range(0, K - deg4(P) + 1):
        for G in allp[k]:
            F = mul(P, G)
            if F not in spf:
                spf[F] = P
got = {1: 0, -1: 0}
tried = 0
out = open(sys.argv[3], 'w')
while got[1] < per or got[-1] < per:
    d = rng.randint(4, 7)
    L = from_digits([rng.randrange(4) for _ in range(d)] + [1])
    tried += 1
    if deg4(deriv4(L)) < 0:
        continue
    A, R = resultant_R4(L)
    a = deg4(A)
    if a == 0 or 2 * a > K or 4 * a + 2 <= d:
        continue
    lamP = {P: lam4(compose4(P, L)) for P in irr}
    lamFL = {ONE: 1}
    lamF = {ONE: 1}
    for k in range(1, K + 1):
        for F in allp[k]:
            P = spf[F]
            G = pdivmod4(F, P)[0]
            lamFL[F] = lamP[P] * lamFL[G]
            lamF[F] = -lamF[G]
    eps = lambda F: lamFL[F] * (lamF[F] if d % 2 else 1)
    R2 = sq4(R)
    F0 = add(ONE, shift(R2, 1))
    F1 = add(ONE, shift(R2, 3))
    c0 = lam4(compose4(F0, L)) * (lam4(F0) if d % 2 else 1)
    c1 = lam4(compose4(F1, L)) * (lam4(F1) if d % 2 else 1)
    if all(eps(P) == c0 ** deg4(P) for P in irr if gcd4(P, R) == ONE):
        continue
    if got[c0] >= per:
        continue
    S = [sum(eps(F) for F in allp[k] if gcd4(F, R) == ONE) for k in range(K + 1)]
    checks = []
    for _ in range(8):
        k = rng.randint(1, K)
        F = rng.choice(allp[k])
        checks.append(lam4(compose4(F, L)) == lamFL[F])
    E1 = sum(S)
    Em1 = sum(s * (-1) ** k for k, s in enumerate(S))
    got[c0] += 1
    out.write(json.dumps({'L_coeffs_low_to_high': [coef(L, i) for i in range(d + 1)], 'd': d, 'a': a,
                          'R_coeffs': [coef(R, i) for i in range(deg4(R) + 1)], 'chi_b0': c0, 'chi_b0_check': c1,
                          'S': S, 'E(1)': E1, 'E(-1)': Em1, 'E(chi_b0)': E1 if c0 == 1 else Em1,
                          'vanish_from_2a': all(S[k] == 0 for k in range(2 * a, K + 1)),
                          'direct_composition_checks_ok': all(checks)}) + '\n')
    out.flush()
out.write(json.dumps({'seed': seed, 'K': K, 'tried': tried, 'n_irr': len(irr)}) + '\n')
