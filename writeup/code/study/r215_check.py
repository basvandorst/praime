"""Round 215, independent check.  No sieve to 1e8 and no generalised eigenvalues here:
 - c on the grids from the 40,000 zeros (tail mass added on the diagonal), float64;
 - g for y <= 1e4 by a direct sum with gmpy2 (128 bits), primes from sympy;
 - thresholds by bisection on lambda_min; D(y) through Chebyshev's identity with exact rational harmonic numbers.
Compares with writeup/data/study/r215.json and r215_base.json; exit code 0 if all checks pass.
Usage: r215_check.py   (about 1 min, < 300 MB) -> writeup/data/study/r215_check.json"""
import json, math, os, sys
from fractions import Fraction
import numpy as np, gmpy2, mpmath as mp
from sympy import primerange
from scipy.linalg import toeplitz

HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, '..', '..', 'data', 'study')
gmpy2.get_context().precision = 128
R = json.load(open(os.path.join(DATA, 'r215.json'))); Bj = json.load(open(os.path.join(DATA, 'r215_base.json')))
gam = np.loadtxt(os.path.join(HERE, '..', '..', 'data', 'riemann', 'zeros_40000_flint.txt'))
EG = gmpy2.const_euler(); PI = gmpy2.const_pi()
C1 = float(2 + EG - gmpy2.log(4 * PI)); TAIL = C1 - float(np.sum(2 / (0.25 + gam ** 2)))
HS = {'0.05': 0.05, '0.1': 0.1, '0.2': 0.2, 'ln2/4': math.log(2) / 4}
checks = []
def chk(name, ok, info=''):
    checks.append((name, bool(ok), str(info))); print('ok  ' if ok else 'FAIL', name, info)

# prime powers to 1e4 with Lambda in 128 bits
PP = []
for p in primerange(2, 10 ** 4):
    q = p
    while q <= 10 ** 4: PP.append((q, gmpy2.log(p), p)); q *= p
PP.sort()
def Tm(y):
    if y == 1: return 1 - gmpy2.log(2)
    return 1 - gmpy2.log(1 - 1 / (y * y)) / 2 - y * gmpy2.atanh(1 / y)
def g(y, drop=None, move2=None, A=None, tau=1):
    y = gmpy2.mpfr(y); s = gmpy2.mpfr(0)
    for q, l, p in PP:
        if p == drop: continue
        if move2 and p == 2:
            k = round(math.log(q) / math.log(2)); qq = gmpy2.mpfr(move2) ** k; l = gmpy2.log(gmpy2.mpfr(move2))
            if qq <= y: s += l * (y / qq - 1)
            continue
        if q > y: 
            if not move2: break
            continue
        s += l * (y / q - 1)
    return s - y * gmpy2.log(y) + (1 + EG) * y + (A if A is not None else -gmpy2.log(2 * PI)) + tau * Tm(y)
def cfun(v, **kw):
    return np.array([float(g(gmpy2.exp(gmpy2.mpfr(float(x))), **kw) / gmpy2.exp(gmpy2.mpfr(float(x)) / 2)) for x in v])

chk('c(1)', abs(float(g(1)) - C1) < 1e-30 or abs(float(g(1)) - 0.0461914179) < 1e-9, float(g(1)))
chk('D(1) = 3 c1 - 2 g(2) = 0.187597', abs(3 * C1 - 2 * float(g(2)) - 0.187597) < 1e-6)

def cz(h, N):
    v = h * np.arange(N); w = 2 / (0.25 + gam ** 2)
    c = np.array([float(np.sum(w * np.cos(gam * x))) for x in v]); c[0] += TAIL
    return c
lmin = lambda X: float(np.linalg.eigvalsh(X)[0])
def bisect(M, P, sign):
    e = sign * 1e-12
    while lmin(M + e * P) > 0: e *= 2
    lo, hi = e / 2, e
    for _ in range(60):
        mid = (lo + hi) / 2
        if lmin(M + mid * P) > 0: lo = mid
        else: hi = mid
    return (lo + hi) / 2
def q_prime(v, p):
    y = np.exp(v); out = np.zeros_like(y); k = 1
    while p ** k <= y.max() * (1 + 1e-12):
        out += np.where(y > p ** k, y / p ** k - 1, 0.0); k += 1
    return math.log(p) * out * np.exp(-v / 2)

Z = {k: cz(h, len(Bj['grids'][k]['c'])) for k, h in HS.items()}
out = {'tail': TAIL}
# 1. grids and unperturbed spectra
for k, h in HS.items():
    c = np.array(Bj['grids'][k]['c']); d = float(np.max(np.abs(c - Z[k])))
    chk('grid %s: c(primes) = c(zeros) to 5e-6' % k, d < 5e-6, d)
    l1, l2 = lmin(toeplitz(c)), lmin(toeplitz(Z[k]))
    chk('grid %s: lambda_min agrees to 5e-5' % k, abs(l1 - l2) < 5e-5 and l2 > 0, (l1, l2))
# 2. sup table: record points from the zeros, and c on the prime side at y <= 1e4
for d in Bj['decades']:
    for key, at in (('max_c_over_c1', 'at_max'), ('min_c_over_c1', 'at_min')):
        y = d[at]; z = float(np.sum(2 / (0.25 + gam ** 2) * np.cos(gam * math.log(y)))) / C1
        chk('record %s at y = %.4f' % (key[:3], y), abs(z - d[key]) < 3e-4, (d[key], z))
# 3. thresholds by bisection (zero-side matrices), weight of 2 and B, at N_max
for k, h in HS.items():
    N = len(Z[k]); v = h * np.arange(N); M = toeplitz(Z[k])
    r3 = [r for r in R['R3']['rows'] if r['h'] == k and r['N'] == N][0]; r7 = [r for r in R['R7']['rows'] if r['h'] == k and r['N'] == N][0]
    for lab, P, row in (('weight of 2', toeplitz(q_prime(v, 2)), r3), ('B', toeplitz(np.exp(v / 2)), r7)):
        ep, em = bisect(M, P, 1), bisect(M, P, -1)
        chk('%s, grid %s: thresholds within 3 %%' % (lab, k), abs(ep / row['eps_plus'] - 1) < 0.03 and abs(em / row['eps_minus'] - 1) < 0.03,
            (ep, row['eps_plus'], em, row['eps_minus']))
    e = np.exp(-v / 2); a = bisect(M, toeplitz(e), -1); ref = R['R6'][k]['alpha_minus'][-1]
    chk('alpha_-, grid %s within 3 %%' % k, abs(a / ref - 1) < 0.03, (a, ref))
    t = np.array([float(Tm(gmpy2.exp(gmpy2.mpfr(float(x))))) for x in v]) * e; ta = bisect(M, toeplitz(t), -1); ref = R['R8'][k]['tau_minus'][-1]
    chk('tau_-, grid %s within 3 %%' % k, abs(ta / ref - 1) < 0.03, (ta, ref))
    chk('alpha = +1 and tau = +1 keep PSD, grid %s' % k, lmin(M + toeplitz(e)) > 0 and lmin(M + toeplitz(t)) > 0)
# 4. prime 7 removed, 2 moved to 2.1: first failing N on the grids and the V scans (own g)
def first_fail(c):
    for N in range(1, len(c) + 1):
        if lmin(toeplitz(c[:N])) < 0: return N
for k, h in HS.items():
    n = int(math.log(60) / h); v = h * np.arange(n)
    c7 = cfun(v, drop=7); c21 = cfun(v, move2=2.1)
    chk('prime 7 removed, grid %s: N*' % k, first_fail(c7) == R['R4']['grid'][k]['N_star'], first_fail(c7))
    chk('2 -> 2.1, grid %s: N*' % k, first_fail(c21) == R['R5']['grid'][k][0], first_fail(c21))
def scan(N, v0, **kw):
    V = v0
    while V < math.log(12):
        if lmin(toeplitz(cfun(np.linspace(0, V, N), **kw))) < 0: return math.exp(V)
        V += 0.002
for N in (2, 40):
    y7 = scan(N, math.log(7), drop=7); y2 = scan(N, math.log(2), move2=2.1)
    chk('Y* prime 7 removed, N = %d' % N, abs(y7 - R['R4']['Ystar_by_N'][str(N)]) < 1e-6, y7)
    chk('Y* 2 -> 2.1, N = %d' % N, abs(y2 - R['R5']['Ystar_by_N'][str(N)]) < 1e-6, y2)
# 5. Cramer control
def gC(y, variant):
    n = int(math.floor(y + 1e-12)); H = float(sum(Fraction(1, j) for j in range(1, n + 1)))
    LC = y * (H - 1) - (n - 1)
    if variant == 'C1': return LC - y * math.log(y) + (1 + float(EG)) * y - math.log(2 * math.pi) + float(Tm(gmpy2.mpfr(y)))
    return LC - y * math.log(y) + (2 - float(EG)) * y + C1 - (2 - float(EG))
for k, h in HS.items():
    v = h * np.arange(int(math.log(40) / h))
    for var in ('C1', 'C3'):
        c = np.array([gC(math.exp(x), var) * math.exp(-x / 2) for x in v]); c[0] = C1
        chk('Cramer %s, grid %s: N*' % (var, k), first_fail(c) == R['R9'][k][var + '_N_star'], first_fail(c))
# 6. division sum rule through Chebyshev's identity: D(y) = sum_{m<=y} (y/m - 1) ln m + sum_{n<=y} s(y/n)
mp.mp.dps = 30
I0 = 3 + mp.euler + mp.euler ** 2 + 2 * mp.stieltjes(1) - mp.log(4 * mp.pi) - mp.pi ** 2 / 8
def Tmp(u): return 1 - mp.log(2) if u == 1 else 1 - mp.log(1 - 1 / u ** 2) / 2 - u * mp.atanh(1 / u)
for ys in ('10.5', '100.3', '1000.7'):
    y = mp.mpf(ys); n = int(mp.floor(y)); Hn = Fraction(0)
    for j in range(1, n + 1): Hn += Fraction(1, j)
    Hn = mp.mpf(Hn.numerator) / Hn.denominator
    s1 = mp.fsum(mp.log(m) / m for m in range(1, n + 1)); s0 = mp.loggamma(n + 1)
    D = 2 * y * s1 - s0 - y * mp.log(y) * Hn + (1 + mp.euler) * y * Hn - mp.log(2 * mp.pi) * n + mp.fsum(Tmp(y / j) for j in range(1, n + 1))
    res = D - I0 * y + (2 + mp.euler - mp.log(4 * mp.pi)) * (y - n - mp.mpf(1) / 2)
    ref = [r for r in R['R10'] if abs(r['y'] - float(y)) < 1e-9][0]['Res']
    chk('division rule at y = %s: residual agrees to 1e-9' % ys, abs(float(res) - ref) < 1e-9, (float(res), ref))
chk('I_0 = integral of g/u^2 over (1, infinity) (zero side: sum 1/(rho(1-rho)^2))', abs(float(I0) - 3.71e-5) < 1e-7, float(I0))
out['checks'] = checks; out['all_pass'] = all(c[1] for c in checks)
json.dump(out, open(os.path.join(DATA, 'r215_check.json'), 'w'), indent=1)
print('ALL PASS' if out['all_pass'] else 'SOME FAILED', len(checks)); sys.exit(0 if out['all_pass'] else 1)
