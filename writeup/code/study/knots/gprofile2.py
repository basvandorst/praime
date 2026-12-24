# Completeness profile of incomplete real character sums: for conductors D = p p' (D = 1 mod 4, p, p' primes) in narrow bins, the mean over the bin of
#   R(L, D) = sum_{l <= L, l non-square} (D/l) / sqrt(L)   as a function of x = L / D.   Also the full sum including squares.
# If the mean is a function of x alone (universal G), the remainder of the kernel law can be integrated from it.
import math, numpy as np; from sympy import primerange
rng = np.random.default_rng(5); PR = np.array(list(primerange(300, 6000)))
LMAX = 600_000; l = np.arange(1, LMAX + 1); issq = np.zeros(LMAX + 1, dtype=bool); issq[np.arange(1, math.isqrt(LMAX) + 1) ** 2] = True; ns = ~issq[1:]
Ls = np.array([int(x) for x in np.exp(np.linspace(math.log(300), math.log(LMAX), 19))])
def kron(D, p, q):
    # (D/l) Jacobi for odd l = (l/p)(l/q) * sign (D = 1 mod 4 -> even character of conductor D, equals Kronecker (D/l) for all l incl. even via (D/2) = (2/D))
    tp = -np.ones(p, dtype=np.int8); tp[0] = 0; tp[(np.arange(1, p) ** 2) % p] = 1
    tq = -np.ones(q, dtype=np.int8); tq[0] = 0; tq[(np.arange(1, q) ** 2) % q] = 1
    odd = l % 2 == 1; v = np.zeros(LMAX, dtype=np.float32)
    # for odd l: (D/l) = (l/D) (D = 1 mod 4) = (l/p)(l/q)
    v[odd] = (tp[l[odd] % p].astype(np.float32) * tq[l[odd] % q].astype(np.float32))
    # even l = 2^e m: (D/2)^e (D/m), (D/2) = 1 if D = 1,7 mod 8 else -1
    chi2 = 1.0 if D % 8 in (1, 7) else -1.0
    m = l.copy(); e = np.zeros(LMAX, dtype=np.int64)
    while True:
        ev = m % 2 == 0
        if not ev.any(): break
        m[ev] //= 2; e[ev] += 1
    v = (chi2 ** e) * (tp[m % p].astype(np.float32) * tq[m % q].astype(np.float32)); return v
for Dlo, Dhi in ((1e5, 1.4e5), (3e5, 4.2e5), (1e6, 1.4e6), (3e6, 4.2e6), (1e7, 1.4e7), (3e7, 3.6e7)):
    pairs = []
    while len(pairs) < 300:
        p, q = rng.choice(PR, 2, replace=False); D = int(p) * int(q)
        if Dlo <= D <= Dhi and D % 4 == 1: pairs.append((D, int(p), int(q)))
    acc_ns = np.zeros(len(Ls)); acc_all = np.zeros(len(Ls)); acc2 = np.zeros(len(Ls))
    for D, p, q in pairs:
        v = kron(D, p, q); cns = np.cumsum(v * ns); call = np.cumsum(v)
        acc_ns += cns[Ls - 1] / np.sqrt(Ls); acc_all += call[Ls - 1] / np.sqrt(Ls); acc2 += (cns[Ls - 1] / np.sqrt(Ls)) ** 2
    n = len(pairs); mns = acc_ns / n; sd = np.sqrt(np.maximum(acc2 / n - mns**2, 0)) / math.sqrt(n)
    Dm = np.mean([d for d, _, _ in pairs])
    print('D ~ %.2e (%d pairs): x = L/D, mean R_ns (+- se), mean R_all:' % (Dm, n))
    print('   ' + ' | '.join('x=%.1e: %+.3f(%.3f) %+.3f' % (L / Dm, mns[i], sd[i], acc_all[i] / n) for i, L in enumerate(Ls) if i % 2 == 0), flush=True)
