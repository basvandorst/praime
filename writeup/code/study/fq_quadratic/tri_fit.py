"""Loop 5c: fit T3(IRR, n = 2) = c0 + c1 q + c2 q^2 + c3 q^3 + beta * q^j * a_E(q) over elliptic curves E of small conductor (Cremona labels, Weierstrass
coefficients [a1,a2,a3,a4,a6]) and j in {0,1,2}; exact rational solve on 5 primes, validate on the rest (integers must match exactly).
Also tries: no curve (pure polynomial, degree 3 and 4) and the polynomial + beta*q^j*a_E(q)^2 variant, and tau(q)/q^k.
Data: triangles2.log (and triangles2_big.log if present).  Prints every exact hit.
"""
import re, glob, itertools
from fractions import Fraction
T = {}
for fn in ['triangles2.log', 'triangles2_big.log']:
    try:
        for line in open(fn):
            m = re.match(r'q=\s*(\d+).*?IRR I=\s*\d+ T3=\s*(-?\d+)', line)
            if m: T[int(m.group(1))] = int(m.group(2))
    except FileNotFoundError: pass
qs = sorted(q for q in T if q >= 7)
print('primes:', qs)
curves = {'11a': [0, -1, 1, -10, -20], '14a': [1, 0, 1, 4, -6], '15a': [1, 1, 1, -10, -10], '17a': [1, -1, 1, -1, -14], '19a': [0, 1, 1, -9, -15],
          '20a': [0, 1, 0, 4, 4], '21a': [1, 0, 0, -4, -1], '24a': [0, -1, 0, -4, 4], '26a': [1, 0, 1, -5, -8], '27a': [0, 0, 1, 0, -7],
          '30a': [1, 0, 1, 1, 2], '32a': [0, 0, 0, 4, 0], '33a': [1, 1, 0, -11, 0], '34a': [1, 0, 0, -3, 1], '35a': [0, 1, 1, 9, 1],
          '36a': [0, 0, 0, 0, 1], '37a': [0, 0, 1, -1, 0], '37b': [0, 1, 1, -23, -50], '48a': [0, 1, 0, -4, -4], '64a': [0, 0, 0, -4, 0],
          '49a': [1, -1, 0, -2, -1], '50a': [1, 0, 1, -1, -2], '56a': [0, 0, 0, 1, 2], '40a': [0, 0, 0, -7, -6], '44a': [0, 1, 0, 3, -1], '45a': [1, -1, 0, 0, -5]}
def a_E(c, q):
    a1, a2, a3, a4, a6 = c; cnt = 0
    sq = {}
    for y in range(q): sq.setdefault((y * y) % q, []).append(y)
    for x in range(q):
        # y^2 + (a1 x + a3) y - (x^3 + a2 x^2 + a4 x + a6) = 0 ; complete the square (q odd): (2y + b)^2 = b^2 + 4 r
        b = (a1 * x + a3) % q; r = (x**3 + a2 * x * x + a4 * x + a6) % q
        disc = (b * b + 4 * r) % q
        cnt += len(sq.get(disc, []))
    return q - cnt        # a_q = q + 1 - #E(F_q), #E includes the point at infinity
def tau(n):
    # Ramanujan tau via the standard recursion on the q-expansion of Delta (small n only)
    N = n + 1; d = [0] * N; d[1] = 1
    # product formula: Delta = q prod (1-q^k)^24 ; compute coefficients
    P = [0] * N; P[0] = 1
    for k in range(1, N):
        for _ in range(24):
            for i in range(N - 1, k - 1, -1): P[i] -= P[i - k]
    return P[n - 1]
def solve_exact(rows, rhs):
    # Gaussian elimination over Fractions; rows: list of lists; returns solution or None
    n = len(rows[0]); A = [list(map(Fraction, r)) + [Fraction(b)] for r, b in zip(rows, rhs)]
    m = len(A); piv = []
    r = 0
    for c in range(n):
        p = next((i for i in range(r, m) if A[i][c] != 0), None)
        if p is None: continue
        A[r], A[p] = A[p], A[r]
        A[r] = [x / A[r][c] for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                f = A[i][c]; A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        piv.append(c); r += 1
        if r == m: break
    if len(piv) < n: return None
    sol = [Fraction(0)] * n
    for i, c in enumerate(piv): sol[c] = A[i][n]
    return sol
def try_model(name, feats):
    k = len(feats(qs[0])); fit_q = qs[:k]; rows = [feats(q) for q in fit_q]; rhs = [T[q] for q in fit_q]
    sol = solve_exact(rows, rhs)
    if sol is None: return
    ok = all(sum(s * f for s, f in zip(sol, feats(q))) == T[q] for q in qs[k:])
    if ok:
        print('EXACT HIT: %s  coefficients %s  (fit on %d primes, validated on %d)' % (name, [str(s) for s in sol], k, len(qs) - k), flush=True)
    return ok
hits = 0
hits += bool(try_model('poly deg 3', lambda q: [1, q, q**2, q**3]))
hits += bool(try_model('poly deg 4', lambda q: [1, q, q**2, q**3, q**4]))
hits += bool(try_model('poly deg 3 + tau/q^5', lambda q: [1, q, q**2, q**3, Fraction(tau(q), q**5)]))
hits += bool(try_model('poly deg 3 + tau/q^4', lambda q: [1, q, q**2, q**3, Fraction(tau(q), q**4)]))
aE = {name: {q: a_E(c, q) for q in qs} for name, c in curves.items()}
for name in curves:
    for j in range(0, 4):
        hits += bool(try_model('poly deg 3 + q^%d a_%s' % (j, name), lambda q, name=name, j=j: [1, q, q**2, q**3, q**j * aE[name][q]]))
        hits += bool(try_model('poly deg 3 + q^%d a_%s^2' % (j, name), lambda q, name=name, j=j: [1, q, q**2, q**3, q**j * aE[name][q]**2]))
        hits += bool(try_model('poly deg 2 + q^%d a_%s + q^%d a^2' % (j, name, j), lambda q, name=name, j=j: [1, q, q**2, q**j * aE[name][q], q**j * aE[name][q]**2]))
print('hits:', hits)
# diagnostics: T3/q^3 and T3/q^3.5 and the sign vs (q mod 8), plus a_E(q)/sqrt(q) correlations for the best few curves
import math
print('q, T3, T3/q^3, T3/q^3.5:')
for q in qs: print('  %2d %10d %8.3f %8.3f' % (q, T[q], T[q] / q**3, T[q] / q**3.5))
best = []
for name in curves:
    xs = [aE[name][q] / math.sqrt(q) for q in qs]; ys = [T[q] / q**3.5 for q in qs]
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    cov = sum((x - mx) * (y - my) for x, y in zip(xs, ys)); vx = sum((x - mx)**2 for x in xs); vy = sum((y - my)**2 for y in ys)
    best.append((cov / math.sqrt(vx * vy + 1e-30), name))
best.sort(reverse=True)
print('correlation of T3/q^3.5 with a_E(q)/sqrt(q):', ['%s %.2f' % (n, c) for c, n in best[:6]], '...', ['%s %.2f' % (n, c) for c, n in best[-3:]])

# ---- wider ansatz: weight 3/4 eta products, symmetric squares, degree-4 polynomial
def eta_product(parts, N):
    """coefficients of prod_k eta(k z)^{e_k} / q^{sum k e_k / 24} as a q-series up to q^N; parts = {k: e_k}"""
    P = [0] * (N + 1); P[0] = 1
    for k, e in parts.items():
        for _ in range(abs(e)):
            if e > 0:
                for i in range(N, k - 1, -1):
                    # multiply by (1 - q^{k m}) for all m: do as product over m
                    pass
    # simpler: build prod_m (1 - q^{km})^{e} for each k
    P = [0] * (N + 1); P[0] = 1
    for k, e in parts.items():
        for m in range(1, N // k + 1):
            for _ in range(e):
                for i in range(N, k * m - 1, -1): P[i] -= P[i - k * m]
    return P
Nmax = max(qs) + 1
forms = {'w4_L5 eta1^4eta5^4': eta_product({1: 4, 5: 4}, Nmax), 'w4_L6 eta1^2eta2^2eta3^2eta6^2': eta_product({1: 2, 2: 2, 3: 2, 6: 2}, Nmax),
         'w4_L8 eta2^4eta4^4': eta_product({2: 4, 4: 4}, Nmax), 'w4_L9 eta3^8': eta_product({3: 8}, Nmax),
         'w3_L8 eta1^2eta2eta4eta8^2': eta_product({1: 2, 2: 1, 4: 1, 8: 2}, Nmax), 'w3_L12 eta2^3eta6^3': eta_product({2: 3, 6: 3}, Nmax),
         'w3_L7 eta1^3eta7^3': eta_product({1: 3, 7: 3}, Nmax), 'w3_L16 eta4^6': eta_product({4: 6}, Nmax), 'w6_L1 none': None}
def coef(F, q):
    # the q-series index shift: eta product with total weight w and sum k e_k = 24 h starts at q^h; coefficient of q^q is P[q - h]
    return F
hits2 = 0
for name, Fc in forms.items():
    if Fc is None: continue
    parts = name.split()[1]
    h = sum(int(a[3:].split('^')[0]) * int(a.split('^')[1]) if '^' in a else int(a[3:]) for a in parts.replace('eta', ' eta').split()) // 24
    f = lambda q, Fc=Fc, h=h: Fc[q - h]
    for j in range(0, 4):
        hits2 += bool(try_model('poly deg 3 + q^%d %s' % (j, name), lambda q, f=f, j=j: [1, q, q**2, q**3, q**j * f(q)]))
        hits2 += bool(try_model('poly deg 4 + q^%d %s' % (j, name), lambda q, f=f, j=j: [1, q, q**2, q**3, q**4, q**j * f(q)]))
for name in curves:
    for j in range(0, 3):
        hits2 += bool(try_model('poly deg 4 + q^%d (a_%s^2 - q)' % (j, name), lambda q, name=name, j=j: [1, q, q**2, q**3, q**4, q**j * (aE[name][q]**2 - q)]))
        hits2 += bool(try_model('poly deg 4 + q^%d a_%s' % (j, name), lambda q, name=name, j=j: [1, q, q**2, q**3, q**4, q**j * aE[name][q]]))
print('hits (wide):', hits2)
print('T3/q^4:', ['%d:%.3f' % (q, T[q] / q**4) for q in qs])
