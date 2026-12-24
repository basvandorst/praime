# Off-diagonal self-dual values Pi(n,n';d), d = (n+n')/2, predicted from the Sp(4) character decomposition + the genus-2 dictionary
# (quintic: h7_closed.E_closed; sextic: Result H, E6 = q(q^2-1)[e_c(A_2) - e_c(A_{1,1})] - E5).  Validation at q = 3 (both), predictions at q = 7, 11, 13.
import sys, json, functools
import sympy as sp
from fractions import Fraction
sys.path.insert(0, '/home/bas/praime/writeup/code/study/fq_quadratic'); sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
import w1_theory as W
W.branching = functools.lru_cache(maxsize=None)(W.branching)
import h7_closed as H
from sp4_chars import weyl, x1, x2
D = H.D
pt = W.pt; tr2 = json.load(open(D + 'pari_tr2.json'))
def sdim(k):
    if k == 2: return -1
    if k < 2 or k % 2: return 0
    return int(pt['dims'][str(k)]['G1']) if str(k) in pt['dims'] else 0
def S1(k, q):
    if k == 2: return -q - 1
    return 0 if sdim(k) == 0 else int(pt['traces'][str(k)]['G1'][str(q)])
def P2(k, q):   # Tr T_{q^2} | S_k(1)
    if str(q) in tr2.get(str(k), {}): return int(tr2[str(k)][str(q)])
    assert sdim(k) == 1, (k, q); return S1(k, q)**2 - q**(k - 1)
def petersen(a, b, q):
    v = -sdim(a + b + 4) * S1(a - b + 2, q) * q**(b + 1) + sdim(a - b + 2) - sdim(a + b + 4) * q**(b + 1) - S1(a + 3, q) + S1(b + 2, q) + (1 if a % 2 == 0 else 0)
    if (a - b, b + 3) == (0, 10): v -= S1(18, q) + q**8 + q**9
    return v
def e1(i, q):
    if i == 0: return q
    if i % 2: return 0
    return -S1(i + 2, q) - 1
def psi2(i, q):
    if i == 0: return q * q
    if i % 2: return 0
    k = i + 2
    if sdim(k) == 0: return -1
    return -(P2(k, q) - sdim(k) * q**(k - 1) + 1)
def A11(a, b, q):
    m = W.branching(a, b); v = Fraction(0)
    for (i, j), c in m.items():
        e = (a + b - i - j) // 2
        if i > j: v += c * e1(i, q) * e1(j, q) * q**e
        elif i == j: v += c * Fraction(1, 2) * (e1(i, q)**2 + (-1)**b * psi2(i, q)) * q**e
    return v
def E5(a, b, q): return H.E_closed(a, b, q)
def E6(a, b, q):
    if (a, b) == (0, 0): return q * (q * q - 1) * q**3 - E5(0, 0, q)
    v = q * (q * q - 1) * (petersen(a, b, q) - A11(a, b, q)) - E5(a, b, q)
    assert v.denominator == 1, (a, b, q, v); return int(v)
def decompose(expr):
    chi = sp.expand(expr); m = {}
    while chi != 0:
        best = None
        for t in sp.Add.make_args(chi):
            c, mon = t.as_coeff_Mul(); pw = sp.Poly(mon * x1**80 * x2**80, x1, x2).monoms()[0]
            i, j = pw[0] - 80, pw[1] - 80
            if best is None or (i, j) > best[0]: best = ((i, j), c)
        (i, j), c = best; assert i >= j >= 0
        m[(i, j)] = int(c); chi = sp.expand(chi - c * weyl(i, j))
    return m
def tr(k): return x1**k + x1**-k + x2**k + x2**-k
decs = {kl: decompose(tr(kl[0]) * tr(kl[1])) for kl in [(1, 1), (1, 3), (1, 5), (1, 7), (3, 7), (5, 7)]}
for kl, m in decs.items(): print('tr U^%d tr U^%d =' % kl, m)
lams = sorted(set(l for d in decs.values() for l in d))
Es5 = json.load(open(D + 'genus2_local_E.json')); Es6 = json.load(open(D + 'sextic_local_E.json'))
bad5 = bad6 = 0
for lam in lams:
    key = '%d,%d' % lam
    for q in [3, 7, 11, 13, 17, 19]:
        if int(Es5[key][str(q)]) != E5(*lam, q): bad5 += 1; print('quintic mismatch', lam, q)
        if str(q) in Es6.get(key, {}) and int(Es6[key][str(q)]) != E6(*lam, q): bad6 += 1; print('sextic mismatch', lam, q, Es6[key][str(q)], E6(*lam, q))
print('dictionary vs measured local-system sums at q = 3..19: quintic mismatches %d, sextic mismatches %d (lambda list: %s)' % (bad5, bad6, lams))
def Pi_th(n, n2, q):
    d = (n + n2) // 2; E = E5 if d == 5 else E6
    tot = 0
    for (k, l), sgn in [((1, 1), 1), ((1, n), -1), ((1, n2), -1), ((n, n2), 1)]:
        for lam, m in decs[(min(k, l), max(k, l))].items():
            e = (k + l - sum(lam)) // 2; tot += sgn * m * q**e * E(*lam, q)
    assert tot % (n * n2) == 0, (n, n2, q, tot); return tot // (n * n2)
def In(n, q): return (q**n - q) // n
def ku(n, n2, d, q, Pi): return Fraction(Pi * q**((n + n2) // 2), (q - 1) * q**(d - 1) * In(n, q) * In(n2, q))
print('\nvalidation at q = 3 (enumeration: Pi(3,7;5) = -15120, Pi(5,7;6) = -11232):')
for (n, n2), v in [((3, 7), -15120), ((5, 7), -11232)]:
    p = Pi_th(n, n2, 3); print('  Pi(%d,%d;%d) theory %d  %s' % (n, n2, (n + n2) // 2, p, 'OK' if p == v else 'FAIL'))
print('\nPREDICTIONS (exact integers; inputs: Sp(4) branching, BFvdG dictionary, Hecke traces of levels 1, 2 and the s[5,1] Siegel forms; no pair data):')
for q in [7, 11, 13]:
    for (n, n2) in [(3, 7), (5, 7)]:
        d = (n + n2) // 2; p = Pi_th(n, n2, q); k = ku(n, n2, d, q, p)
        print('  q=%2d  Pi(%d,%d;%d) = %d    ku = %s = %.6f    f = ku + 1 = %+.6f   q*f = %+.4f   q^2*f = %+.4f' % (q, n, n2, d, p, k, float(k), float(k) + 1, q * (float(k) + 1), q * q * (float(k) + 1)))
    print('  q=%2d  Pi(3,5;4) = %d  (theorem: -(q-1)q^3(q^4-1)/15), ku = -q^2/(q^2-1) = %.6f, f = -1/(q^2-1) = %+.6f' % (q, -(q - 1) * q**3 * (q**4 - 1) // 15, -q * q / (q * q - 1), -1 / (q * q - 1)))
print('\nextra validation at q = 5 (enumeration: Pi(3,7;5) = -422400, Pi(5,7;6) = -6072000; q = 5 is not among the dictionary primes):')
for (n, n2), v in [((3, 7), -422400), ((5, 7), -6072000)]:
    try:
        p = Pi_th(n, n2, 5); print('  Pi(%d,%d;%d) theory %d  %s' % (n, n2, (n + n2) // 2, p, 'OK' if p == v else 'FAIL'))
    except Exception as e: print('  not computable at q = 5:', repr(e)[:100])
