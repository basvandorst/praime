"""Two-variable Ramanujan expansion of the four-point singular series S_4({0,g,g2,g+g2}) over F_q[t]:
(1) check the local Fourier coefficients A_P(alpha,beta) against brute force;
(2) check the exact decomposition  sum_{g2 in V} S_4^(D)(g,g2) - N S_2^(D)(g)^2 = N * tail(g),
    tail(g) = sum_{m | P_D, deg m > n} prod_{P not| m} A_P(0,0) * sum_{beta != 0, deg beta < deg m - n} prod_{P | m} T_P(beta_P, y_P),
    T_P(b, y) = sum_{a mod P, (a,b) != (0,0)} A_P(a,b) e(a y / P),  y_P = g * (m/P)^{-1} mod P,
at q = 3, n = 5, truncation D = 2 (primes of degree <= 2), by direct enumeration of all 2^6 moduli.
Polynomials over F_q are encoded as integers in base q (coefficient list low -> high)."""
import itertools, cmath, math, sys
q = 3; n = 5; D = 2
N = q ** n

def to_list(a):
    l = []
    while a: l.append(a % q); a //= q
    return l
def to_int(l):
    r = 0
    for c in reversed(l): r = r * q + c
    return r
def deg(a): return len(to_list(a)) - 1
def mul(a, b):
    A, B = to_list(a), to_list(b)
    if not A or not B: return 0
    r = [0] * (len(A) + len(B) - 1)
    for i, x in enumerate(A):
        for j, y in enumerate(B): r[i + j] = (r[i + j] + x * y) % q
    return to_int(r)
def divmod_(a, m):
    A, M = to_list(a), to_list(m); dm = len(M) - 1; inv = pow(M[-1], q - 2, q)
    Q = [0] * max(1, len(A) - dm)
    while len(A) - 1 >= dm and any(A):
        if A[-1] == 0: A.pop(); continue
        c = A[-1] * inv % q; k = len(A) - 1 - dm; Q[k] = c
        for j in range(dm + 1): A[k + j] = (A[k + j] - c * M[j]) % q
        A.pop()
    return to_int(Q), to_int(A)
def mod(a, m): return divmod_(a, m)[1]
def add(a, b):
    A, B = to_list(a), to_list(b); L = max(len(A), len(B)); A += [0] * (L - len(A)); B += [0] * (L - len(B))
    return to_int([(x + y) % q for x, y in zip(A, B)])
def neg(a): return to_int([(-x) % q for x in to_list(a)])
def sub(a, b): return add(a, neg(b))
def is_irred(m):
    d = deg(m)
    if d <= 0: return False
    for f in range(q, q ** (d // 2 + 1)):
        if deg(f) >= 1 and mod(m, f) == 0: return False
    return True
def monics(d): return [to_int(list(low) + [1]) for low in itertools.product(range(q), repeat=d)]
primes = [m for d in range(1, D + 1) for m in monics(d) if is_irred(m)]
print("primes:", [to_list(p) for p in primes])
# residue field element e(a/P): the additive character on F_q[t]/P: e(x) = exp(2 pi i Tr(res_{t^-1}(x/P)) / p) ... use the
# standard: e(a g / P) = psi(coefficient of t^{deg P - 1} in (a g mod P)) with psi(c) = exp(2 pi i c / q) (q prime here).
def e_frac(a, P):  # e(a / P) for a mod P
    r = mod(a, P); l = to_list(r); dP = deg(P); c = l[dP - 1] if len(l) >= dP else 0
    return cmath.exp(2j * math.pi * c / q)
def nu4(a, b, P):
    pts = {0, mod(a, P), mod(b, P), mod(add(a, b), P)}
    return len(pts)
def f4(a, b, P):
    S = q ** deg(P); return (1 - nu4(a, b, P) / S) / (1 - 1 / S) ** 4
def s2(a, P):
    S = q ** deg(P); nu = 1 if mod(a, P) == 0 else 2; return (1 - nu / S) / (1 - 1 / S) ** 2
# (1) local coefficients: A_P(alpha,beta) = S^-2 sum_{a,b mod P} f4(a,b) e(-(alpha a + beta b)/P)
def residues(P): return list(range(q ** deg(P)))  # all polys of degree < deg P
def A_formula(al, be, P):
    S = q ** deg(P); al, be = mod(al, P), mod(be, P)
    if al == 0 and be == 0:
        return 1 + 1 / (S - 1) ** 3
    return (2 * (be == 0) + 2 * (al == 0) + (mod(add(al, be), P) == 0) + (al == be) - 3 / S) / (S ** 2 * (1 - 1 / S) ** 4)
maxerr = 0
for P in primes:
    R = residues(P); S = q ** deg(P)
    for al in R:
        for be in R:
            direct = sum(f4(a, b, P) * e_frac(neg(add(mul(al, a), mul(be, b))), P) for a in R for b in R) / S ** 2
            maxerr = max(maxerr, abs(direct - A_formula(al, be, P)))
print("(1) local coefficient formula: max |direct - formula| =", maxerr)
# (2) decomposition
V = list(range(N))
def S4D(g, g2):
    r = 1.0
    for P in primes: r *= f4(g, g2, P)
    return r
def S2D(g):
    r = 1.0
    for P in primes: r *= s2(g, P)
    return r
def inv_mod(a, P):  # inverse of a mod P (P irreducible), brute force
    for x in residues(P):
        if mod(mul(a, x), P) == 1: return x
    raise ValueError
def T_P(b, y, P):
    tot = 0
    for a in residues(P):
        if a == 0 and mod(b, P) == 0: continue
        tot += A_formula(a, b, P) * e_frac(mul(a, y), P)
    return tot
def tail(g):
    tot = 0
    for k in range(1, len(primes) + 1):
        for sub in itertools.combinations(primes, k):
            m = 1
            for P in sub: m = mul(m, P)
            d = deg(m)
            if d <= n: continue
            pref = 1.0
            for P in primes:
                if P not in sub: pref *= A_formula(0, 0, P)
            cof = {}
            for P in sub:
                mP = 1
                for Q in sub:
                    if Q != P: mP = mul(mP, Q)
                cof[P] = mod(mul(g, inv_mod(mod(mP, P), P)), P)
            s = 0
            for be in range(1, q ** (d - n)):   # beta != 0, deg beta < d - n
                pr = 1
                for P in sub: pr *= T_P(mod(be, P), cof[P], P)
                s += pr
            tot += pref * s
    return tot
import random
random.seed(1)
for g in [1, 2, 3, 5, 10, 80, 150, 242]:
    direct = sum(S4D(g, g2) for g2 in V) - N * S2D(g) ** 2
    tl = N * tail(g)
    print(f"g={to_list(g)}  direct {direct:+.6f}   N*tail {tl.real:+.6f} (imag {tl.imag:.1e})   diff {direct - tl.real:+.2e}")
