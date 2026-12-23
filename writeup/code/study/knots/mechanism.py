"""Lane C, experiment 3: mechanism of the variance deficit of real-character prime sums for conductor m between P and P^3.
Primes q: first N primes 1 mod 4, P = largest.  S_m = sum_q (q/m).  g = <S_m^2>/N.
A. prime moduli m = p near P^u, u = 1.3, 1.6, 2.0, 2.5  (does the deficit need a composite conductor?)
B. m = p p' at u = 1.3 with split f = ln p / ln m = 0.15, 0.30, 0.50  (does it depend on the smaller factor being < P?)
C. at u = 1.3, f = 0.5: the correlation E_m[chi_m(q) chi_m(q')] binned by w = ln(q q')/ln m and by ln q/ln P
   (where does the negative correlation sit?).
FROZEN before the run: if the deficit is a property of the real character of conductor m alone, A gives g(1.3) in
[0.70, 0.82] and g(2.5) in [0.90, 1.0], and B is flat in f within 2 se.  No prediction for C.
"""
import sys, math, numpy as np, gmpy2
from sympy import primerange, nextprime
rng = np.random.default_rng(23)

def primes_1mod4(N):
    out = []
    for p in primerange(5, 10**9):
        if p % 4 == 1:
            out.append(p)
            if len(out) == N: break
    return np.array(out, dtype=np.int64)

def rand_prime_1mod4(lo, hi):
    while True:
        x = nextprime(int(rng.integers(lo, hi)) | 1)
        if x % 4 == 1: return x

def chi_vec(m, Ql):
    return np.array([int(gmpy2.jacobi(q, m)) if m % q else 0 for q in Ql], dtype=np.int8)

def g_of(ms, Ql, N):
    S = np.array([chi_vec(m, Ql).sum() for m in ms], dtype=float)
    return np.mean(S**2) / N, np.std(S**2) / math.sqrt(len(ms)) / N

def main(N, nmod):
    Q = primes_1mod4(N); P = int(Q[-1]); lnP = math.log(P); Ql = [int(q) for q in Q]
    print('N = %d, P = %d, lnP = %.3f' % (N, P, lnP), flush=True)
    print('A. prime moduli (done earlier: 0.8321, 0.8398, 0.9207, 0.9564 at u = 1.3, 1.6, 2.0, 2.5)')
    resA = {1.3: (0.8321, 0.0318), 2.5: (0.9564, 0.0353)}
    for u in []:
        lo = P ** u
        ms = [rand_prime_1mod4(int(lo * 0.9), int(lo * 1.1)) for _ in range(nmod)]
        resA[u] = g_of(ms, Ql, N)
        print('  u = %.1f  g = %.4f +- %.4f' % (u, *resA[u]), flush=True)
    print('B. two-prime moduli at u = 1.3, split f')
    resB = {}
    for f in [0.15, 0.30, 0.50]:
        ms = []
        for _ in range(nmod):
            a = P ** (1.3 * f); b = P ** (1.3 * (1 - f))
            p = rand_prime_1mod4(max(5, int(a * 0.5)), int(a * 2) + 40); pp = rand_prime_1mod4(int(b * 0.9), int(b * 1.1))
            while pp == p: pp = rand_prime_1mod4(int(b * 0.9), int(b * 1.1))
            ms.append(p * pp)
        resB[f] = g_of(ms, Ql, N)
        print('  f = %.2f  (p ~ P^%.2f, p\' ~ P^%.2f)  g = %.4f +- %.4f' % (f, 1.3 * f, 1.3 * (1 - f), *resB[f]), flush=True)
    print('C. correlation structure at u = 1.3, f = 0.5')
    X = np.zeros((nmod, N), dtype=np.float32); lm = np.zeros(nmod)
    for t in range(nmod):
        a = P ** 0.65
        p = rand_prime_1mod4(int(a * 0.9), int(a * 1.1)); pp = rand_prime_1mod4(int(a * 0.9), int(a * 1.1))
        while pp == p: pp = rand_prime_1mod4(int(a * 0.9), int(a * 1.1))
        m = p * pp; lm[t] = math.log(m); X[t] = chi_vec(m, Ql)
    C = (X.T @ X) / nmod                       # E[chi(q) chi(q')]
    np.fill_diagonal(C, 0)
    lq = np.log(Q.astype(float)); lnm = lm.mean()
    g = 1 + C.sum() / N
    print('  g from the correlation matrix = %.4f  (total off-diagonal sum / N = %.4f)' % (g, C.sum() / N))
    W = (lq[:, None] + lq[None, :]) / lnm
    print('  by w = ln(q q\')/ln m   (sum of C over the bin, divided by N; fair signs 0 +- %.4f per bin-pair)' % (1 / math.sqrt(nmod)))
    edges = np.arange(0.4, 2.01, 0.1)
    for a, b in zip(edges[:-1], edges[1:]):
        sel = (W >= a) & (W < b); np.fill_diagonal(sel, False)
        if sel.sum() == 0: continue
        print('    w in [%.1f, %.1f): pairs %8d  sum C / N = %+.4f   mean C = %+.5f (se %.5f)'
              % (a, b, sel.sum(), C[sel].sum() / N, C[sel].mean(), 1 / math.sqrt(nmod * sel.sum())))
    print('  by the size of q alone: row sums of C (sum over q\' of E[chi(q)chi(q\')]) binned by ln q / ln P')
    r = C.sum(axis=1); v = lq / lnP
    for a in np.arange(0.3, 1.01, 0.1):
        sel = (v >= a) & (v < a + 0.1)
        if sel.sum(): print('    ln q/lnP in [%.1f, %.1f): primes %5d  mean row sum = %+.4f' % (a, a + 0.1, sel.sum(), r[sel].mean()))
    ok = 0.70 <= resA[1.3][0] <= 0.82 and 0.90 <= resA[2.5][0] <= 1.0
    print(('PASS' if ok else 'FAIL') + ' A: prime moduli show the deficit as predicted')
    gs = [resB[f][0] for f in resB]; ses = [resB[f][1] for f in resB]
    flat = max(gs) - min(gs) < 2 * math.sqrt(max(ses)**2 + min(ses)**2)
    print(('PASS' if flat else 'FAIL') + ' B: flat in the split f')

if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 2400, int(sys.argv[2]) if len(sys.argv) > 2 else 1500)
