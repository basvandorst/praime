"""Round 194: Lambert series of the singular series and the constants of the class sums.

H1  <ln cond chi>_q = g(q) = ln q - [2|q] ln 2 - sum_{p|q odd} ln p/(p-1)        (q = 1..300)
H2  Z_0(q;lam) = lam/phi(q) - 1/2 ln(2 pi lam) + 1/2 g(q) + o(1)                  (q with 8|q, composite q)
H3  prime q, coprime r: sum_{n=r(q)} S(n) e^{-n/lam} = lam (q-2)/(q-1)^2 + E(q) + O_r(q) + o(1)

Run from writeup/code/study:  python3 r194.py   (needs ~200 MB)
"""
import math, json
import numpy as np
import mpmath as mp
from sympy import factorint, totient, divisors, primerange, primitive_root

C2 = 0.66016181584686957393
D = 3_200_000
LAMS = (3e4, 1e5)

def mu(n):
    f = factorint(n)
    return 0 if any(e > 1 for e in f.values()) else (-1) ** len(f)

def nprim(f):  # number of primitive characters of conductor f
    return sum(mu(f // d) * int(totient(d)) for d in divisors(f))

def mean_logcond(q):
    return sum(nprim(f) * math.log(f) for f in divisors(q)) / int(totient(q))

def g(q):
    s = math.log(q) - (math.log(2) if q % 2 == 0 else 0.0)
    return s - sum(math.log(p) / (p - 1) for p in factorint(q) if p > 2)

# ---------- H1
h1 = max(abs(mean_logcond(q) - g(q)) for q in range(1, 301))
print("H1: max |<ln cond> - g(q)| over q = 1..300 :", h1)

# ---------- singular series on even n <= D
sieve = np.ones(D + 1, bool); sieve[:2] = False
for i in range(2, int(D ** 0.5) + 1):
    if sieve[i]: sieve[i * i::i] = False
pr = np.nonzero(sieve)[0]
S = np.full(D + 1, 2 * C2); S[1::2] = 0
for p in pr[1:]:
    S[p::p] *= (p - 1) / (p - 2)
ev = np.arange(2, D + 1, 2); S = S[ev]
assert D > 30 * max(LAMS)

def class_sum(q, r, lam):
    sel = ev % q == r
    return float((S[sel] * np.exp(-ev[sel] / lam)).sum())

c = -0.5 * math.log(2 * math.pi)
# ---------- H2
print("\nH2: zero-class constant c_0(q) = Z_0 - lam/phi + 1/2 ln lam  vs  -1/2 ln 2pi + 1/2 g(q)")
h2 = {}
for q in (8, 16, 24, 32, 40, 48, 12, 18, 20, 36, 60, 72, 15, 45, 9, 27):
    phi = int(totient(q))
    cs = [class_sum(q, 0, l) - l / phi + 0.5 * math.log(l) for l in LAMS]
    pred = c + 0.5 * g(q)
    h2[q] = dict(c0=cs, pred=pred, diff=[x - pred for x in cs])
    print("q=%2d  c_0 = %+.5f (3e4) %+.5f (1e5)  pred %+.5f  diff %+.5f %+.5f" % (q, cs[0], cs[1], pred, cs[0] - pred, cs[1] - pred))

# ---------- H3
def characters(q):  # prime q: all characters as arrays chi[n], n = 0..q-1
    gr = primitive_root(q); phi = q - 1
    ind = np.zeros(q, int); x = 1
    for k in range(phi):
        ind[x] = k; x = x * gr % q
    chis = []
    for j in range(phi):
        chi = np.exp(2j * np.pi * j * ind / phi); chi[0] = 0
        chis.append(chi)
    return chis

mp.mp.dps = 25
PMAX = 2_000_000
plist = list(primerange(3, PMAX))

def euler_product(chibar, q):
    """prod_{p not | 2q} (1 + chibar(p)/(p-2)) = L(1, chibar) (1 - chibar(2)/2) prod_{p odd} (1 + chibar(p)/(p-2))(1 - chibar(p)/p)."""
    # L(1,chibar) = prod_p (1 - chibar(p)/p)^-1 over all p (chibar(q)=0 handles p=q).
    # prod_{p != 2} (1 + chibar(p)/(p-2)) = L(1,chibar) * (1 - chibar(2)/2) * prod_{p odd} (1 + chibar(p)/(p-2)) (1 - chibar(p)/p)
    vals = [complex(chibar[n % q]) for n in range(q)]
    # L(1, chi) = -(1/q) sum_{a=1}^{q-1} chi(a) psi(a/q) for non-principal chi (digamma formula)
    L = complex(-sum(mp.mpc(vals[a]) * mp.digamma(mp.mpf(a) / q) for a in range(1, q)) / q)
    parr = np.array(plist, dtype=float)
    cp = np.array([vals[int(p) % q] for p in plist])
    prod = np.prod((1 + cp / (parr - 2)) * (1 - cp / parr))
    return L * (1 - vals[2 % q] / 2) * prod

print("\nH3: prime q, coprime classes: constant = class sum - lam (q-2)/(q-1)^2  vs  E(q) + O_r(q)")
h3 = {}
for q in (3, 5, 7, 11, 13):
    chis = characters(q); phi = q - 1
    E = -0.5 * math.log(q) * (q - 2) / (q - 1) ** 2
    odd = [chi for chi in chis if abs(chi[q - 1] + 1) < 1e-9]
    ns = np.arange(1, q)
    O = np.zeros(q)
    for chi in odd:
        a = (np.conj(chi[1:]) * (0.5 - ns / q)).sum() / phi
        ep = euler_product(np.conj(chi), q)
        # sum_e g(e) conj(chi)(e) over even squarefree e, g(e) = prod_{p|e, p>2} 1/(p-2) = conj(chi)(2) * Euler product
        term = 2 * C2 * a * np.conj(chi[2 % q]) * complex(ep)
        for r in range(1, q):
            O[r] += (term * chi[r]).real
    h3[q] = {}
    for r in range(1, q):
        cs = [class_sum(q, r, l) - l * (q - 2) / (q - 1) ** 2 for l in LAMS]
        pred = E + O[r]
        h3[q][r] = dict(const=cs, E=E, O=O[r], diff=[x - pred for x in cs])
        print("q=%2d r=%2d  const %+.5f (3e4) %+.5f (1e5)  E %+.5f  O_r %+.5f  diff %+.5f %+.5f  [no-odd diff %+.5f]"
              % (q, r, cs[0], cs[1], E, O[r], cs[0] - pred, cs[1] - pred, cs[1] - E))

ok1 = h1 < 1e-9
ok2 = all(abs(v['diff'][1]) < 0.01 and (abs(v['diff'][1]) <= abs(v['diff'][0]) or abs(v['diff'][1]) < 0.003) for v in h2.values())
ok3 = all(abs(v['diff'][1]) < 0.005 for q in h3 for v in h3[q].values())
ctrl = max(abs(v['const'][1] - v['E']) for v in h3[3].values()) > 0.1
print("\nH1 pass:", ok1, " H2 pass:", ok2, " H3 pass:", ok3, " control (q=3 fails without odd part):", ctrl)
json.dump(dict(h1=h1, h2=h2, h3={q: {r: v for r, v in d.items()} for q, d in h3.items()}, pass_=[ok1, ok2, ok3, ctrl]),
          open("r194.json", "w"), indent=1, default=float)
