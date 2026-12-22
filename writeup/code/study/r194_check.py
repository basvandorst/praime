"""Round 194 check: independent recomputation of H1, H2, H3 with plain integers and brute-force sums.

H1: mean log-conductor from explicitly constructed characters (CRT, conductor by kernel test) for q <= 60.
H2: zero-class constant from S(n) built with sympy.factorint, lam = 1e4, D = 3e5.
H3: odd part for q = 3, 5, 7 from the brute-force partial sums B(X) = sum_{e<=X} g(e) conj(chi)(e)
    (no L-values, no Euler products), compared with the measured class constants at lam = 1e4.
"""
import math, cmath
import numpy as np
from sympy import factorint, totient, primerange, primitive_root, divisors, gcd

C2 = 0.66016181584686957393

# ---------- characters mod q (all q): CRT of prime-power components
def chars_mod(q):
    f = factorint(q)
    comps = []
    for p, k in f.items():
        pk = p ** k
        if p == 2 and k >= 3:
            # (Z/2^k)^* = <-1> x <5>
            ind = {}
            for s in (0, 1):
                x = (-1) ** s % pk
                for t in range(2 ** (k - 2)):
                    ind[x] = (s, t); x = x * 5 % pk
            comps.append((pk, [lambda a, s=s, t=t, pk=pk, k=k, ind=ind: (lambda st: cmath.exp(2j * math.pi * (s * st[0] / 2 + t * st[1] / 2 ** (k - 2))))(ind[a % pk])
                               for s in range(2) for t in range(2 ** (k - 2))]))
        else:
            g = primitive_root(pk) if pk > 2 else 1
            phi = int(totient(pk)); ind = {}; x = 1
            for j in range(phi):
                ind[x] = j; x = x * g % pk
            comps.append((pk, [lambda a, j=j, phi=phi, pk=pk, ind=ind: cmath.exp(2j * math.pi * j * ind[a % pk] / phi) for j in range(phi)]))
    chis = [lambda a: 1.0]
    for pk, lst in comps:
        chis = [lambda a, c=c, l=l: c(a) * l(a) for c in chis for l in lst]
    return chis

def conductor(chi, q):
    for f in divisors(q):
        # chi has period f on units iff chi(a) = 1 for all a = 1 mod f coprime to q
        if all(abs(chi(a) - 1) < 1e-9 for a in range(1, q + 1) if (a - 1) % f == 0 and gcd(a, q) == 1):
            return f
    return q

def g_formula(q):
    return math.log(q) - (math.log(2) if q % 2 == 0 else 0) - sum(math.log(p) / (p - 1) for p in factorint(q) if p > 2)

worst = 0
for q in range(1, 61):
    chis = chars_mod(q)
    assert len(chis) == int(totient(q))
    m = sum(math.log(conductor(c, q)) for c in chis) / len(chis)
    worst = max(worst, abs(m - g_formula(q)))
print("H1 check (explicit characters, q <= 60): max |mean ln cond - g(q)| =", worst)

# ---------- S(n) from factorint
D = 300_000; lam = 1e4
S = {}
for n in range(2, D + 1, 2):
    v = 2 * C2
    for p in factorint(n):
        if p > 2: v *= (p - 1) / (p - 2)
    S[n] = v

def class_sum(q, r):
    return sum(v * math.exp(-n / lam) for n, v in S.items() if n % q == r)

c = -0.5 * math.log(2 * math.pi)
print("H2 check (factorint S, lam = 1e4): q, c_0, prediction, diff")
h2ok = True
for q in (8, 16, 12, 18, 24, 15, 9):
    c0 = class_sum(q, 0) - lam / int(totient(q)) + 0.5 * math.log(lam)
    pred = c + 0.5 * g_formula(q)
    print("  q=%2d  %+.5f  %+.5f  %+.5f" % (q, c0, pred, c0 - pred))
    h2ok &= abs(c0 - pred) < 0.01

# ---------- H3 brute force: g(e) and partial sums of g(e) conj(chi)(e)
X = 3_000_000
g = np.zeros(X + 1); g[2::2] = 1.0; sqf = np.ones(X + 1, bool)
for p in primerange(2, int(X ** 0.5) + 1):
    sqf[p * p::p * p] = False
for p in primerange(3, X + 1):
    g[p::p] /= (p - 2)
g[~sqf] = 0
idx = np.arange(X + 1)
print("H3 check (brute-force B(X), lam = 1e4): q, r, measured const, E + O_r (brute), diff")
h3ok = True
for q in (3, 5, 7):
    gr = primitive_root(q); ind = np.zeros(q, int); x = 1
    for k in range(q - 1): ind[x] = k; x = x * gr % q
    E = -0.5 * math.log(q) * (q - 2) / (q - 1) ** 2
    O = np.zeros(q)
    for j in range(q - 1):
        chi = np.exp(2j * np.pi * j * ind / (q - 1)); chi[0] = 0
        if abs(chi[q - 1] + 1) > 1e-9: continue  # odd characters only
        ns = np.arange(1, q)
        a = (np.conj(chi[1:]) * (0.5 - ns / q)).sum() / (q - 1)
        B = (g * np.conj(chi)[idx % q]).sum()  # brute-force sum_e g(e) conj(chi)(e), e <= X
        for r in range(1, q):
            O[r] += (2 * C2 * a * B * chi[r]).real
    for r in range(1, q):
        const = class_sum(q, r) - lam * (q - 2) / (q - 1) ** 2
        print("  q=%d r=%d  %+.5f  %+.5f  %+.5f" % (q, r, const, E + O[r], const - E - O[r]))
        h3ok &= abs(const - E - O[r]) < 0.01
print("H2 ok:", h2ok, " H3 ok:", h3ok)
