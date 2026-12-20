import json
import random
import sys
from f2c import *

seed = int(sys.argv[1])
K = 11
rng = random.Random(seed)
irr = irreducibles(K)
spf = spf_table(K, irr)
out = open(sys.argv[2], 'w')
n = 0
bad_all = 0
bad_all_mod2 = 0
bad_coprime = 0
while n < 40:
    d = rng.randint(4, 9)
    L = rand_L(rng, d)
    if deriv(L) == 0:
        continue
    A, R = resultant_R(L)
    a = deg(A)
    if a == 0:
        continue
    n += 1
    lamP, lamFL, lamF = sign_tables(L, K, irr, spf)
    R2 = sq(R)
    g_all = {}
    g_mod2 = {}
    g_cop = {}
    nonc = 0
    for k in range(2 * a + 1, 2 * a + 4):
        for F in range(1 << k, 1 << (k + 1)):
            e = lamFL[F] * (lamF[F] if d % 2 else 1)
            s = F >> (k - 1) & 1
            r = pmod(F, R2)
            g_all.setdefault((k, s, r), set()).add(e)
            g_mod2.setdefault((k % 2, s, r), set()).add(e)
            if gcd(F, R) == 1:
                g_cop.setdefault((k, s, r), set()).add(e)
            else:
                nonc += 1
    checks = []
    for _ in range(10):
        k = rng.randint(2 * a + 1, 2 * a + 3)
        F = mul(R, (1 << (k - deg(R))) | rng.getrandbits(k - deg(R)))
        checks.append(lam(compose(F, L)) == lamFL[F])
    ka = sum(len(v) > 1 for v in g_all.values())
    km = sum(len(v) > 1 for v in g_mod2.values())
    kc = sum(len(v) > 1 for v in g_cop.values())
    bad_all += ka > 0
    bad_all_mod2 += km > 0
    bad_coprime += kc > 0
    out.write(json.dumps({'L': bin(L)[2:], 'd': d, 'a': a, 'R': bin(R)[2:], 'noncoprime_F': nonc,
                          'mixed_keys_all_F': ka, 'mixed_keys_all_F_degmod2': km, 'mixed_keys_coprime_F': kc,
                          'direct_noncoprime_checks_ok': all(checks)}) + '\n')
out.write(json.dumps({'seed': seed, 'n_L': n, 'L_with_mixed_signs_all_F': bad_all,
                      'L_with_mixed_signs_all_F_degmod2_key': bad_all_mod2,
                      'L_with_mixed_signs_coprime_F_only': bad_coprime}) + '\n')
