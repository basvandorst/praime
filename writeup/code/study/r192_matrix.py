"""Round 192 (theory check): the two-point class matrix of the exact 1D gap law, Phi_ab + Phi_ba - 2 lam/phi^2 for units
a != b mod q, against the character sum K(b/a)/phi, K(u) = (1/phi) sum_chi chi(u) ln cond(chi), on the exact singular
series to 1.2e6 at lam = 3e4 (numbers quoted in consec/CONDUCTOR_22DEC.md)."""
import numpy as np, math
from sympy import totient, divisors, factorint
D = 1_200_000; C2 = 0.66016181584686957393
sieve = np.ones(D + 1, bool); sieve[:2] = False
for i in range(2, int(D ** 0.5) + 1):
    if sieve[i]: sieve[i * i::i] = False
pr = np.nonzero(sieve)[0]; S = np.full(D + 1, 2 * C2); S[1::2] = 0
for p in pr[1:]: S[p::p] *= (p - 1) / (p - 2)
ev = np.arange(2, D + 1, 2); S = S[ev]


def mu(n):
    f = factorint(n); return 0 if any(e > 1 for e in f.values()) else (-1) ** len(f)


def Nd(d, q):
    n = 1
    for p, k in factorint(q).items():
        n *= p ** (k - 1) * ((p - 1) if d % p == 0 else (p - 2))
    return n


def K(u, q):
    """(1/phi) sum_chi chi(u) ln cond chi, by sum_{chi of conductor exactly f} chi(u) = sum_{e | f} mu(f/e) phi(e) [u = 1 mod e]."""
    phi = int(totient(q)); tot = 0.0
    for f in divisors(q):
        if f > 1:
            tot += math.log(f) * sum(mu(f // e) * int(totient(e)) * (1 if (u - 1) % e == 0 else 0) for e in divisors(f))
    return tot / phi


if __name__ == '__main__':
    lam = 3e4
    for q in (3, 5, 7, 9, 15, 21):
        phi = int(totient(q)); units = [a for a in range(q) if math.gcd(a, q) == 1]
        Zr = {r: float((S[ev % q == r] * np.exp(-ev[ev % q == r] / lam)).sum()) / Nd(r, q) for r in range(q)}
        vals = {}; worst = 0.0
        for a in units:
            for b in units:
                if a != b:
                    r = (b - a) % q; u = (b * pow(a, -1, q)) % q
                    sv = Zr[r] + Zr[(-r) % q] - 2 * lam / phi ** 2; zv = K(u, q) / phi
                    vals.setdefault(round(zv, 5), set()).add(round(sv, 5)); worst = max(worst, abs(sv - zv))
        print('q = %2d: distinct character-sum values %s; sieve values found for them %s; max |sieve - characters| %.5f' %
              (q, sorted(vals), [sorted(v) for _, v in sorted(vals.items())], worst))
