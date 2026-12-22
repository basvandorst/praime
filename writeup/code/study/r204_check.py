#!/usr/bin/env python3
"""Round 204, independent recomputation (no import from r204.py).

 A  point counts by listing the squares; Stepanov's count formulas recomputed; the stored kernel vectors
    (p = 101) rebuilt into R(x) with plain integers: R != 0, degree, order of vanishing >= m at every x with
    f(x)^((p-1)/2) = sign or f(x) = 0 (repeated division by x - a), hence the bound floor(deg R/m).
 B  A_n from a different source: wp by the Weierstrass recursion (g2 = 4, g3 = 0), sl = wp^(-1/2) (n <= 404);
    Lagrange inversion of arcsl (n <= 61); the equation sl'^2 = 1 - sl^4 modulo two 61-bit primes for the
    stored-size run (n <= 2001, own recursion-free check of the numbers recomputed here by the series
    sl'' = -2 sl^3 written with rational coefficients); valuations and sums with plain integers.
 C  the eleven registered candidates by other routes (wp recursion, pow = exp(alpha log), sigma in t by its
    differential equation in t), compared with r204_C.json.
Run: (ulimit -v 900000; timeout 1500 nice python3 r204_check.py)
"""
import json, math, os, sys
from fractions import Fraction
from gmpy2 import mpq, mpz
import gmpy2, sympy

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, '..', '..', 'data', 'study')
ok_all = True
def check(name, cond):
    global ok_all
    ok_all &= bool(cond)
    print(('ok   ' if cond else 'FAIL ') + name)

# ------------------------------------------------------------------ A
A = json.load(open(os.path.join(DATA, 'r204_A.json')))
def feval(f, x, p):
    v = 0
    for c in reversed(f): v = (v * x + c) % p
    return v
bad = 0; worst = {3: 0.0, 5: 0.0}; cmin = {3: 9, 5: 9}; cmax = {3: 0, 5: 0}; weil_viol = 0
for r in A['table']:
    p, d, f = r['p'], r['d'], r['f']
    sq = {x * x % p for x in range(1, p)}
    vals = [feval(f, x, p) for x in range(p)]
    Np = sum(v in sq for v in vals); N0 = sum(v == 0 for v in vals); Nm = p - Np - N0
    if (Np, N0, Nm) != (r['Nplus'], r['Nzero'], r['Nminus']): bad += 1
    # Stepanov's count: smallest J with 2AJ > sum_l (A + l(d-1) + J - 1); D = dm + A - 1 + d(p-1)/2 + p(J-1)
    Aa = (p - d) // 2; best = None
    for m in range(1, int(4 * p ** 0.5) + 1):
        J = 1
        while 2 * Aa * J <= m * (Aa + J - 1) + (d - 1) * m * (m - 1) // 2: J += 1
        D = d * m + Aa - 1 + d * (p - 1) // 2 + p * (J - 1)
        if best is None or D // m < best[3]: best = (m, J, D, D // m)
    if best != (r['m'], r['J'], r['D'], r['bound']): bad += 1
    if best[3] < max(Np, Nm) + N0: bad += 1
    if abs(Np - Nm) > (d - 1) * math.sqrt(p): weil_viol += 1
    c = (best[3] - p / 2) / math.sqrt(p); cmin[d] = min(cmin[d], c); cmax[d] = max(cmax[d], c)
    worst[d] = max(worst[d], abs(Np - Nm) / math.sqrt(p))
check('A: 556 table rows (counts, m, J, D, bound) reproduced, bound >= true count', bad == 0 and len(A['table']) == 556)
check('A: Weil |N+ - N-| <= (d-1) sqrt p on all rows', weil_viol == 0)
print('     (bound - p/2)/sqrt p: d=3 in [%.3f, %.3f], d=5 in [%.3f, %.3f]; max |N+ - N-|/sqrt p: %.3f, %.3f'
      % (cmin[3], cmax[3], cmin[5], cmax[5], worst[3], worst[5]))

print('     d    p   m   J      D  bound  N+  N0  N-  Weil(N+)   m/sqrt p')
for r in A['table']:
    if r['p'] in (101, 211, 401, 601, 809, 1009, 1511, 1999):
        print('  %4d %4d %3d %3d %6d %5d %4d %2d %4d %5d      %.2f' % (r['d'], r['p'], r['m'], r['J'], r['D'], r['bound'], r['Nplus'], r['Nzero'], r['Nminus'], r['weil'], r['m'] / math.sqrt(r['p'])))
for d in (3, 5):
    t = [r['m'] / math.sqrt(r['p']) for r in A['table'] if r['d'] == d]
    print('     d=%d: optimal m/sqrt p in [%.2f, %.2f]' % (d, min(t), max(t)))
for cu in A['curves']:
    if cu['p'] in (101, 1999):
        sel = [r for r in cu['rows'] if r[0] in (1, 2, 4, 8, 16, 24, 32, 40, 48, 64, 96, 128, 160)]
        print('     count curve d=%d p=%d  m: bound (model p/2 + dm/2 + (d-1)p/(2m)):' % (cu['d'], cu['p']), ' '.join('%d: %d (%.0f)' % (r[0], r[3], r[4]) for r in sel))
print('     linear algebra (r204_A.json; only the four p = 101 solutions are re-verified below):')
print('     p d m sign | J_count equations rank extra | bound_count | D_min bound_min | true')
for r in A['linear_algebra']:
    if not r.get('curve'):
        print('  ', *[r[k] for k in ('p', 'd', 'm', 'sign', 'J_count', 'equations', 'rank', 'extra', 'bound_count', 'D_min', 'bound_min', 'true')])
for d in (3, 5):
    cur = [r for r in A['linear_algebra'] if r.get('curve') and r['d'] == d]
    print('     p=101 d=%d  m: bound_count/bound_min/extra :' % d, ' '.join('%d: %d/%d/%d' % (r['m'], r['bound_count'], r['bound_min'], r['extra']) for r in cur))
    if d == 3: law = all(r['extra'] == 2 * (r['m'] // 2) for r in A['linear_algebra'] if r['d'] == 3)
    else: law = all(r['extra'] == (r['m'] * (r['m'] + 2) // 2 if r['m'] % 2 == 0 else (r['m'] - 1) * (r['m'] + 3) // 2) for r in A['linear_algebra'] if r['d'] == 5)
    check('A: rank law, d=%d: rank = m(A + J - 1) + %s on all %d linear-algebra rows (as stored)' % (d, '2 floor(m/2)' if d == 3 else 'm(m+2)/2 (m even), (m-1)(m+3)/2 (m odd)', len([r for r in A['linear_algebra'] if r['d'] == d])), law)

def pmul(a, b, p):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): out[i + j] = (out[i + j] + x * y) % p
    return out
def ppow(a, e, p):
    r = [1]
    while e:
        if e & 1: r = pmul(r, a, p)
        a = pmul(a, a, p); e >>= 1
    return r
for sol in A['solutions']:
    p, d, m, sign, f, J, Aa, vec, D = (sol[k] for k in ('p', 'd', 'm', 'sign', 'f', 'J', 'A', 'vec', 'D'))
    g = ppow(f, (p - 1) // 2, p); fm = ppow(f, m, p)
    R = [0] * (d * m + Aa + d * (p - 1) // 2 + p * J + 5)
    for j in range(J):
        rj = vec[2 * Aa * j:2 * Aa * j + Aa]; sj = vec[2 * Aa * j + Aa:2 * Aa * (j + 1)]
        term = pmul(sj, g, p)
        for i, c in enumerate(rj): term[i] = (term[i] + c) % p
        term = pmul(term, fm, p)
        for i, c in enumerate(term): R[i + p * j] = (R[i + p * j] + c) % p
    while R and R[-1] == 0: R.pop()
    deg = len(R) - 1
    pts = [x for x in range(p) if feval(f, x, p) == 0 or pow(feval(f, x, p), (p - 1) // 2, p) == (sign % p)]
    minmult = 10 ** 9; total = 0
    for a in pts:
        Q = R[:]; mult = 0
        while True:
            # divide Q by (x - a)
            q = [0] * (len(Q) - 1); carry = 0
            for i in range(len(Q) - 1, 0, -1):
                carry = (Q[i] + carry * a) % p; q[i - 1] = carry
            rem = (Q[0] + carry * a) % p
            if rem: break
            Q = q; mult += 1
        minmult = min(minmult, mult); total += mult
    check('A: R(x) for p=%d d=%d m=%d sign=%+d: nonzero, deg %d = D_min, order >= %d at all %d points (min %d, sum %d <= deg), bound %d'
          % (p, d, m, sign, deg, m, len(pts), minmult, total, deg // m),
          deg == D and deg > 0 and minmult >= m and total <= deg and len(pts) <= deg // m)

# ------------------------------------------------------------------ B and C: series by other routes
N = 404
def mul(a, b, n=N):
    out = [mpq(0)] * (n + 1)
    for i in range(n + 1):
        if a[i] == 0: continue
        ai = a[i]
        for j in range(n + 1 - i):
            if b[j] != 0: out[i + j] += ai * b[j]
    return out
def log_s(g, n=N):
    """log g, g[0] = 1: n l_n = n g_n - sum_{k=1}^{n-1} k l_k g_{n-k}."""
    l = [mpq(0)] * (n + 1)
    for i in range(1, n + 1):
        acc = i * g[i]
        for k in range(1, i):
            if l[k] != 0 and g[i - k] != 0: acc -= k * l[k] * g[i - k]
        l[i] = acc / i
    return l
def exp_s(l, n=N):
    e = [mpq(0)] * (n + 1); e[0] = mpq(1)
    for i in range(1, n + 1):
        acc = mpq(0)
        for k in range(1, i + 1):
            if l[k] != 0 and e[i - k] != 0: acc += k * l[k] * e[i - k]
        e[i] = acc / i
    return e
def pw(g, alpha, n=N):
    return exp_s([alpha * x for x in log_s(g, n)], n)

# Weierstrass recursion: wp = z^-2 + sum_{k>=2} c_k z^(2k-2), c_2 = g2/20, c_3 = g3/28,
# c_k = 3/((2k+1)(k-3)) sum_{m=2}^{k-2} c_m c_{k-m}
K = N // 2 + 4
c = [mpq(0)] * (K + 1); c[2] = mpq(4, 20); c[3] = mpq(0)
for k in range(4, K + 1):
    c[k] = mpq(3, (2 * k + 1) * (k - 3)) * sum(c[m_] * c[k - m_] for m_ in range(2, k - 1))
z2wp = [mpq(0)] * (N + 5); z2wp[0] = mpq(1)
for k in range(2, K + 1):
    if 2 * k <= N + 4: z2wp[2 * k] = c[k]
NN = N + 4
sl_over_z = pw(z2wp, mpq(-1, 2), NN)                 # sl = wp^(-1/2)
sl = [mpq(0)] + sl_over_z[:NN]
An = {n: sl[n] * gmpy2.fac(n) for n in range(1, NN + 1, 4)}
check('B: A_n integers, A_5 = -12, A_9 = 3024 (wp recursion route)', all(a.denominator == 1 for a in An.values()) and An[5] == -12 and An[9] == 3024)

# Lagrange inversion: n [z^n] sl = [t^(n-1)] (arcsl(t)/t)^(-n), n <= 61
M0 = 61
Zt = [Fraction(0)] * (M0 + 1)
for k in range(M0 // 4 + 1): Zt[4 * k] = Fraction(math.comb(2 * k, k), 4 ** k * (4 * k + 1))
okL = True
for n in range(1, M0 + 1, 4):
    h = [Fraction(0)] * n; h[0] = Fraction(1)      # (Zt)^(-n) up to t^(n-1)
    for i in range(1, n):
        h[i] = sum((-n * k - (i - k)) * Zt[k] * h[i - k] for k in range(4, i + 1, 4)) / i
    okL &= (h[n - 1] / n * math.factorial(n) == Fraction(int(An[n].numerator)))
check('B: Lagrange inversion of arcsl agrees for n <= 61', okL)

# A_n to 2001 here: rational recursion for c_n = A_n/n! from sl'' = -2 sl^3, in the variable w = z^4
# (sl = z S(w)); then the first-order equation sl'^2 = 1 - sl^4 is checked modulo two primes.
Kb = 500
S = [mpz(0)] * (Kb + 1)
def lemn_mod(q):
    s = [0] * (Kb + 1); s[0] = 1
    S2 = [0] * (Kb + 1); S3 = [0] * (Kb + 1)
    for k in range(Kb + 1):
        S2[k] = sum(s[i] * s[k - i] for i in range(k + 1)) % q
        S3[k] = sum(S2[i] * s[k - i] for i in range(k + 1)) % q
        if k < Kb:   # (4k+5)(4k+4) s_{k+1} = -2 S3_k
            s[k + 1] = (-2 * S3[k]) * pow((4 * k + 5) * (4 * k + 4), -1, q) % q
    # sl' = sum (4k+1) s_k w^k ; sl^4 = w * S^4
    d1 = [(4 * k + 1) * s[k] % q for k in range(Kb + 1)]
    lhs = [sum(d1[i] * d1[k - i] for i in range(k + 1)) % q for k in range(Kb + 1)]
    S4 = [sum(S2[i] * S2[k - i] for i in range(k + 1)) % q for k in range(Kb + 1)]
    rhs = [(1 if k == 0 else 0) - (S4[k - 1] if k >= 1 else 0) for k in range(Kb + 1)]
    return s, all((lhs[k] - rhs[k]) % q == 0 for k in range(Kb + 1))
B = json.load(open(os.path.join(DATA, 'r204_B.json')))
q1, q2 = 2305843009213693951, 2305843009213693921
s1, okq1 = lemn_mod(q1); s2, okq2 = lemn_mod(q2)
check('B: sl\'^2 = 1 - sl^4 mod two 61-bit primes up to z^2001', okq1 and okq2)
okm = all(int(An[n].numerator) % q1 == s1[(n - 1) // 4] * math.factorial(n) % q1 for n in range(1, NN + 1, 4))
check('B: mod-q series agrees with the exact A_n of the wp route (n <= 405)', okm)

# exact A_n to 2001 with plain Python integers (EGF convolution written independently, in w-indexing)
a = [1]; U = []; W = []
for k in range(Kb):
    U.append(sum(math.comb(4 * k + 2, 4 * i + 1) * a[i] * a[k - i] for i in range(k + 1)))
    W.append(sum(math.comb(4 * k + 3, 4 * i + 2) * U[i] * a[k - i] for i in range(k + 1)))
    a.append(-2 * W[k])
check('B: integer recursion agrees with the mod-q series (n <= 2001) and the wp route (n <= 405)',
      all(a[k] % q1 == s1[k] * math.factorial(4 * k + 1) % q1 and a[k] % q2 == s2[k] * math.factorial(4 * k + 1) % q2 for k in range(Kb + 1))
      and all(a[(n - 1) // 4] == int(An[n].numerator) for n in range(1, NN + 1, 4)))

R_ = float(sympy.N(sympy.gamma(sympy.Rational(1, 4)) ** 2 / (2 * sympy.sqrt(2 * sympy.pi)) / sympy.sqrt(2), 30))
rowsB = {r['n']: r for r in B['rows']}
viol = 0; okB = True; maxratio = 0; v2ok = True
P3 = [p for p in sympy.primerange(3, 2002) if p % 4 == 3]
def vp(x, p):
    e = 0
    while x % p == 0: x //= p; e += 1
    return e
tabB = []
for k in range(1, Kb + 1):
    n = 4 * k + 1; x = abs(a[k]); L = math.log(x)
    S3 = S3pred = T = th = M3 = M3s = 0.0
    for p in P3:
        if p > n: break
        e = vp(x, p); fl = n * p // (p * p - 1)
        if e < fl: viol += 1
        lp = math.log(p); S3 += e * lp; S3pred += fl * lp; T += n * p / (p * p - 1) * lp
        th += lp; M3 += lp / p; M3s += p * lp / (p * p - 1)
    v2 = vp(x, 2); v2ok &= (v2 == (n - 1) // 2)
    ratio = math.exp(L + (n + 1) * math.log(R_) - math.lgamma(n + 1) - math.log(4)); maxratio = max(maxratio, ratio)
    r = rowsB[n]
    okB &= all(abs(u - v) <= 1e-9 * max(1, abs(v)) for u, v in ((L, r['logA']), (S3, r['S3']), (S3pred, r['S3pred']), (T, r['T']), (M3, r['M3']), (th, r['theta3'])))
    # the inequality of the note: n M3* - theta < log|A_n| - v2 log 2
    okB &= (n * M3s - th < L - v2 * math.log(2)) and (S3 <= L - v2 * math.log(2))
    if n in (101, 201, 401, 801, 1201, 1601, 2001):
        s2n = bin(n).count('1')
        tabB.append((n, L, v2 * math.log(2), S3, S3pred, T, r['S3gt'], r['S1'], r['logcof'], S3 / L, M3, M3s, th / n,
                     (L + th) / n, (L - v2 * math.log(2) + th) / n, (math.lgamma(n + 1) - (n - s2n) * math.log(2) + th) / n,
                     math.lgamma(n + 1)))
check('B: v_p(A_n) >= floor(np/(p^2-1)), all p = 3 (4), p <= n <= 2001 (0 violations)', viol == 0)
check('B: v_2(A_n) = (n-1)/2 for 5 <= n <= 2001', v2ok)
check('B: sums of r204_B.json reproduced; Chebyshev inequalities hold for every n', okB)
check('B: |A_n| <= 4.07 n! R^(-n-1) for 5 <= n <= 2001 (max ratio %.6f at n = 5)' % maxratio, maxratio * 4 < 4.07)
print('     n   log|A_n|  v2 log2      S3   S3pred        T  S3(p>n)  S1(<1e6)   log cof    rho |    M3    M3*  th/n | B_lem B_lem,2 B_fact | log n!')
for t in tabB:
    print('  %4d %10.2f %8.2f %8.2f %8.2f %8.2f %8.2f %9.2f %9.2f %6.4f | %.4f %.4f %.4f | %.4f %.4f %.4f | %.2f' % t)
nB = len(B['rows'])
print('     n with a prime 1 mod 4 (< 1e6) dividing A_n: %d of %d; with a prime 3 mod 4 in (n, 1e6): %d; with excess over the floor: %d (max total excess %d)'
      % (sum(1 for r in B['rows'] if r['p1']), nB, sum(1 for r in B['rows'] if r['p3big']), sum(1 for r in B['rows'] if r['excess']),
         max(sum(e for _, e in r['excess']) for r in B['rows'])))
n = 2001; parts = {'inert': 0.0, 'split': 0.0, 'two': 0.0}
for p in sympy.primerange(2, n + 1):
    e = 0; q = p
    while q <= n: e += n // q; q *= p
    parts['two' if p == 2 else ('inert' if p % 4 == 3 else 'split')] += e * math.log(p)
print('     log 2001! = %.2f = inert %.2f + split %.2f + two %.2f;  (n+1) log R - log 4 = %.2f; R = %.10f' % (math.lgamma(n + 1), parts['inert'], parts['split'], parts['two'], (n + 1) * math.log(R_) - math.log(4), R_))
print('     deficit log|A_n| - S3 and (1/2) n log n:', ' '.join('%d: %.1f / %.1f' % (t[0], t[1] - t[3], 0.5 * t[0] * math.log(t[0])) for t in tabB))
print('     closed bound log n - 1 - log R + (theta + (1/2) log(2 pi n) + log(4.07/R) + 1/(12n))/n at 2001: %.4f; with theta/n -> 2 log 2: %.4f' % (rowsB[2001]['B_closed'], rowsB[2001]['B_uncond']))
print('     M3(n) - (1/2) log n at n = 2001: %.4f' % (tabB[-1][10] - 0.5 * math.log(2001)))

# ------------------------------------------------------------------ C
Cj = json.load(open(os.path.join(DATA, 'r204_C.json')))['candidates']
one = [mpq(0)] * (NN + 1); one[0] = mpq(1)
slN = sl[:NN + 1]
sl2 = mul(slN, slN, NN)
cand = {}
cand['C0 sl'] = slN
cand['C1 sl^2'] = sl2
cand['C2 sl^3'] = mul(sl2, slN, NN)
# cl from cl^2 (1 + sl^2) = 1 - sl^2: cl = exp((1/2)(log(1 - sl^2) - log(1 + sl^2)))
lm = log_s([one[i] - sl2[i] for i in range(NN + 1)], NN); lp_ = log_s([one[i] + sl2[i] for i in range(NN + 1)], NN)
cand['C3 cl'] = exp_s([(lm[i] - lp_[i]) / 2 for i in range(NN + 1)], NN)
qq = [mpq(0)] * (NN + 1)
for k in range(2, K + 1):
    if 2 * k - 2 <= NN: qq[2 * k - 2] = c[k]
cand['C4 wp-1/z^2'] = qq
# sigma: log(sigma/z) = - sum c_k z^(2k) / ((2k)(2k-1))
ls = [mpq(0)] * (NN + 1)
for k in range(2, K + 1):
    if 2 * k <= NN: ls[2 * k] = -c[k] / ((2 * k) * (2 * k - 1))
sz = exp_s(ls, NN)
cand['C5 sigma'] = [mpq(0)] + sz[:NN]
# sigma_2 = sigma sqrt(wp) = (sigma/z) sqrt(z^2 wp)
sg2 = mul(sz, pw(z2wp[:NN + 1], mpq(1, 2), NN), NN)
cand['C6 sigma_2'] = sg2
cand['C7 sigma^2 wp'] = mul(mul(sz, sz, NN), z2wp[:NN + 1], NN)
z2 = [mpq(0)] * (NN + 1); z2[2] = mpq(1)
cand['C8 sigma_1'] = mul(sz, pw([z2wp[i] - z2[i] for i in range(NN + 1)], mpq(1, 2), NN), NN)
# sigma in t: zeta(t) = 1/t - sum_{k>=1} binom(2k,k) 4^-k t^(4k-1)/(4k-1) (d zeta/dz = -1/t^2, dz = dt/sqrt(1-t^4)),
# d log(phi)/dt = zeta(t)/sqrt(1 - t^4), phi(t) = sigma(arcsl t)
bw = [mpq(0)] * (NN + 2)                       # (1 - t^4)^(-1/2)
for k in range(NN // 4 + 1): bw[4 * k] = mpq(math.comb(2 * k, k), 4 ** k)
tz = [mpq(0)] * (NN + 2); tz[0] = mpq(1)       # t zeta(t)
for k in range(1, NN // 4 + 1): tz[4 * k] = -mpq(math.comb(2 * k, k), 4 ** k * (4 * k - 1))
prod = mul(tz[:NN + 1], bw[:NN + 1], NN)       # t * d log(phi)/dt = 1 + ...
lphi = [mpq(0)] * (NN + 1)
for i in range(1, NN + 1): lphi[i] = prod[i] / i
phi_over_t = exp_s(lphi, NN)
cand['C9 sigma(arcsl t)'] = [mpq(0)] + phi_over_t[:NN]
cand['C10 (sigma(arcsl t)/t)^2'] = mul(phi_over_t, phi_over_t, NN)
okC = True; tabC = []
for name, co in cand.items():
    rows = []
    for i, n0 in enumerate((101, 201, 401)):
        n = next(k for k in range(n0, N + 1) if co[k] != 0)
        V = co[n] * gmpy2.fac(n); num = abs(int(V.numerator)); den = int(V.denominator)
        size = math.log(num) - math.log(den); S_ = T_ = 0.0
        for p in P3:
            if p > n: break
            S_ += (vp(num, p) - vp(den, p)) * math.log(p); T_ += n * p / (p * p - 1) * math.log(p)
        r = Cj[name]['rows'][i]
        okC &= (r['n'] == n and abs(r['S'] - S_) < 1e-7 and abs(r['logV'] - size) < 1e-7 and abs(r['rho'] - S_ / size) < 1e-9)
        rows.append((n, S_ / size, S_ / T_, size / (0.5 * math.lgamma(n + 1)), vp(num, 3) - vp(den, 3)))
    beats = rows[2][1] >= 0.6 and rows[2][1] >= rows[1][1]
    okC &= (beats == Cj[name]['beats_half'])
    tabC.append((name, rows, beats))
check('C: all eleven candidates reproduced by the second route (n, S, log|V|, rho, rule R1)', okC)
print('     candidate                   n: rho F G v_3   (three indices)   beats 1/2')
for name, rows, beats in tabC:
    print('  %-26s' % name + ' | '.join('%d: %.3f %.3f %.3f %d' % r for r in rows) + '   ' + str(beats))
# sigma: v_p against n/(p^2-1)
co = cand['C5 sigma']
print('     sigma: v_p(n! [z^n] sigma) and n/(p^2-1):',
      [(n, p, vp(abs(int((co[n] * gmpy2.fac(n)).numerator)), p), round(n / (p * p - 1), 1)) for n in (101, 201, 401) for p in (3, 7, 11)])
print('ALL OK' if ok_all else 'SOME CHECK FAILED')
