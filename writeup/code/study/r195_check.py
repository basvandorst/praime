"""Independent check of round 195: no sieve of S, no characters, no Euler products.
(1) Lambert side brute force: Z_r(q; lam) = 2 C2 sum_e g(e) u^{e m0} / (1 - u^{e q'}) over even squarefree e <= E,
    compared with the sieve values of r195.json at lam = 1e5 (identity check), and evaluated at lam = 1e6.
(2) K(q, r) rebuilt from brute-force class constants: C_u = lim [sum_{e1 <= X, e1 = u (q')} 2 C2 g(e1) - (kappa/phi) ln X]
    at X = E, and I_theta = constant term of Gamma(s) zeta(s, theta) at s = 0 by numerical differentiation (mpmath).
usage: python3 r195_check.py"""
import math, json, sys
import numpy as np
import mpmath as mp
mp.mp.dps = 30
C2 = 0.66016181584686957393
E = 30_000_000
QS = (10, 14, 15, 21)

# g(e2) for odd squarefree e2 <= E (0 otherwise), by a prime sieve
sv = np.ones(E + 1, bool); sv[:2] = False
for i in range(2, int(E ** 0.5) + 1):
    if sv[i]: sv[i * i::i] = False
primes = np.nonzero(sv)[0]; del sv
g = np.zeros(E + 1); g[1::2] = 1.0
for p in primes[1:]:
    g[p::p] /= (p - 2)
    if p * p <= E: g[p * p::p * p] = 0.0
g[::2] = 0.0
print("g sieved; sum_{e2 odd sqfree} 2 C2 g(e2)/e2 =", 2 * C2 * (g[1:] / np.arange(1, E + 1)).sum(), "(exact 2)")
kappa_all = 2 * C2 * g.sum(); print("2 C2 sum_{e2 <= E} g(e2) - ln E =", kappa_all - math.log(E), " (predicted gamma + ln 2 =", 0.5772156649 + math.log(2), ")")

def sqfree_divs(n):
    out = []
    for d in range(1, n + 1):
        if n % d == 0 and all((d // p) % p != 0 for p in range(2, d + 1) if d % p == 0 and all(p % k for k in range(2, p))):
            out.append(d)
    return out

def factor_primes(n):
    return [p for p in range(2, n + 1) if n % p == 0 and all(p % k for k in range(2, p))]

def g_small(n):
    return math.prod(1 / (p - 2) for p in factor_primes(n) if p > 2)

def Z_brute(q, r, lam):
    """2 C2 sum_e g(e) u^{e m0}/(1 - u^{e q'}), e = G e1, G = gcd(e, q)."""
    tot = 0.0
    for G in sqfree_divs(math.gcd(q, r) if r else q):
        if (q % 2 == 0) != (G % 2 == 0): continue
        qp = q // G; rho = (r // G) % qp
        e2 = np.arange(1, E + 1, 2); w = g[e2]; keep = w > 0
        for p in factor_primes(q):
            keep &= (e2 % p != 0)
        e2 = e2[keep]; w = w[keep]
        e1 = e2 if G % 2 == 0 else 2 * e2
        e = G * e1
        if qp == 1:
            m0 = np.ones_like(e)
        else:
            inv = np.array([pow(a, -1, qp) if math.gcd(a, qp) == 1 else 0 for a in range(qp)])
            m0 = (rho * inv[e1 % qp]) % qp; m0[m0 == 0] = qp
        x = e.astype(float) / lam
        tot += g_small(G) * float((w * np.exp(-m0 * x) / (-np.expm1(-qp * x))).sum())
    return 2 * C2 * tot

def I_theta(theta):
    f = lambda s: mp.gamma(s) * mp.zeta(s, theta) - mp.zeta(0, theta) / s
    return float(mp.limit(f, 0))

def K_brute(q, r, lam):
    kappa = math.prod((p - 2) / (p - 1) for p in factor_primes(q) if p > 2)
    K = 0.0
    for G in sqfree_divs(math.gcd(q, r) if r else q):
        if (q % 2 == 0) != (G % 2 == 0): continue
        qp = q // G; rho = (r // G) % qp
        M = q * (2 if G % 2 == 1 else 1)
        e2 = np.arange(1, E + 1, 2); w = g[e2]; keep = w > 0
        for p in factor_primes(q):
            keep &= (e2 % p != 0)
        e2 = e2[keep]; w = w[keep]
        e1 = e2 if G % 2 == 0 else 2 * e2
        units = [u for u in range(qp) if math.gcd(u, qp) == 1] if qp > 1 else [0]
        phi = len(units)
        for u in units:
            sel = (e1 % qp == u) if qp > 1 else np.ones_like(e1, bool)
            Cu = 2 * C2 * w[sel].sum() - (kappa / phi) * math.log(E)      # class constant, brute force at X = E
            if qp == 1: theta = 1.0
            else:
                m0 = (rho * pow(u, -1, qp)) % qp; theta = (m0 if m0 else qp) / qp
            K += g_small(G) * ((0.5 - theta) * ((kappa / phi) * math.log(lam / M) + Cu) + (kappa / phi) * I_theta(theta))
    return K

if __name__ == '__main__':
    d = json.load(open('r195.json'))
    worst_id = 0.0; worst_K = 0.0; rows = {}
    for q in QS:
        for r, v in d[str(q)]['rows'].items():
            r = int(r); c = v['c']
            zb5 = Z_brute(q, r, 1e5); ident = zb5 - v['Z'][1]
            zb6 = Z_brute(q, r, 1e6); K6 = K_brute(q, r, 1e6); diff6 = zb6 - 1e6 * c - K6
            worst_id = max(worst_id, abs(ident)); worst_K = max(worst_K, abs(diff6))
            rows['%d_%d' % (q, r)] = dict(Z_brute_1e5=zb5, Z_sieve_1e5=v['Z'][1], identity_diff=ident, Z_brute_1e6=zb6, K_brute_1e6=K6, K_formula_1e5=v['K'], diff_1e6=diff6)
            print("q=%2d r=%2d  Lambert - sieve (1e5): %+.2e   at 1e6: Z - lam c = %+.6f  K(brute) = %+.6f  diff %+.6f" % (q, r, ident, zb6 - 1e6 * c, K6, diff6), flush=True)
    print("worst identity diff", worst_id, " worst formula diff at 1e6", worst_K)
    json.dump(dict(rows=rows, worst_identity=worst_id, worst_formula_1e6=worst_K, E=E), open('r195_check.json', 'w'), indent=1)
