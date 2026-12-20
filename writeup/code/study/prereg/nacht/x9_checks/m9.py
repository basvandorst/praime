import json
import random
import sys
from f2c import *

seed = int(sys.argv[1])
K = int(sys.argv[2])
rng = random.Random(seed)
irr = irreducibles(K)
spf = spf_table(K, irr)
want = {1: 20, -1: 20}
got = {1: 0, -1: 0}
info_b1 = 0
tried = 0
out = open(sys.argv[3], 'w')
while got[1] < want[1] or got[-1] < want[-1] or info_b1 < 10:
    d = rng.randint(5, 10)
    L = rand_L(rng, d)
    tried += 1
    if deriv(L) == 0:
        continue
    A, R = resultant_R(L)
    a = deg(A)
    if a == 0 or 2 * a - 1 > K:
        continue
    b1zero = 4 * a + 2 > d
    if not b1zero and info_b1 >= 10:
        continue
    lamP, lamFL, lamF = sign_tables(L, K, irr, spf)
    eps = lambda F: lamFL[F] * (lamF[F] if d % 2 else 1)
    R2 = sq(R)
    F0 = 1 ^ mul(2, R2)
    F1 = 1 ^ mul(8, R2)
    c0 = lam(compose(F0, L)) * (lam(F0) if d % 2 else 1)
    c1 = lam(compose(F1, L)) * (lam(F1) if d % 2 else 1)
    tb = all(eps(P) == c0 ** deg(P) for P in irr if gcd(P, R) == 1)
    if tb:
        continue
    if b1zero and got[c0] >= want[c0]:
        continue
    S = []
    T = []
    for k in range(K + 1):
        s = 0
        t = 0
        for F in range(1 << k, 1 << (k + 1)):
            if gcd(F, R) != 1:
                continue
            s += eps(F)
            t += lamFL[F]
        S.append(s)
        T.append(t)
    checks = []
    for _ in range(15):
        k = rng.randint(1, min(K, 8))
        F = (1 << k) | rng.getrandbits(k)
        checks.append(lam(compose(F, L)) == lamFL[F])
    E1 = sum(S)
    Em1 = sum(s * (-1) ** k for k, s in enumerate(S))
    Ec = E1 if c0 == 1 else Em1
    vanish = all(S[k] == 0 for k in range(2 * a, K + 1)) if b1zero else all(S[k] == 0 for k in range(2 * a + 1, K + 1))
    rec = {'L': bin(L)[2:], 'd': d, 'a': a, 'R': bin(R)[2:], 'b1zero': b1zero, 'chi_b0': c0, 'chi_b0_check': c1,
           'S': S, 'E(1)': E1, 'E(-1)': Em1, 'E(chi_b0)': Ec, 'vanish_from_bound': vanish,
           'direct_composition_checks_ok': all(checks)}
    if d % 2:
        Rf = [P for P in irr if deg(P) <= deg(R) and pmod(R, P) == 0]
        num = [0] * (K + 1)
        num[0] = 1
        for P in Rf:
            e = 2 * deg(P)
            num = [num[i] - (num[i - e] if i >= e else 0) for i in range(K + 1)]
        z = [0] * (K + 1)
        for i in range(K + 1):
            z[i] = sum(num[j] * (2 ** ((i - j) // 2) if (i - j) % 2 == 0 else 0) for j in range(i + 1))
        inv = [0] * (K + 1)
        inv[0] = 1
        for i in range(1, K + 1):
            inv[i] = -sum(S[j] * inv[i - j] for j in range(1, i + 1))
        pred = [sum(z[j] * inv[i - j] for j in range(i + 1)) for i in range(K + 1)]
        rec['T'] = T
        rec['genfun_ok'] = pred == T
    if b1zero:
        got[c0] += 1
        rec['set'] = 'main'
    else:
        info_b1 += 1
        rec['set'] = 'b1_nonzero_info'
    out.write(json.dumps(rec) + '\n')
    out.flush()
out.write(json.dumps({'seed': seed, 'K': K, 'tried': tried}) + '\n')
