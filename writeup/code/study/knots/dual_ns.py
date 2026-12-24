# Dual-side decomposition of the pair term per Möbius index a (k = a^2 b, b odd):  sum_{b odd} chi_D(b) Phi(a^2 b/M)
#   = (M/(a^2 sqrt D)) sum_n chi_D(n) [Fh(nM/(a^2 D)) - (chi_D(2)/2) Fh(nM/(2 a^2 D))],   chi_D = (./D) Jacobi, D = pp', p, p' = 1 mod 4.
# squares n = j^2 give the kernel part, non-squares the remainder. Checked against the exact k-side value per a.
import sys, math, numpy as np; from sympy import primerange, mobius
P0 = int(sys.argv[1]); u = float(sys.argv[2]); AMAX = int(sys.argv[3])
Q = np.array([p for p in primerange(5, P0 + 1) if p % 4 == 1]); P = max(primerange(3, P0 + 1)); M = P ** u
tabs = {int(p): (-np.ones(int(p), dtype=np.int8)) for p in Q}
for p, t in tabs.items(): t[0] = 0; t[(np.arange(1, p) ** 2) % p] = 1
def Fh(xi): z = 2 * np.pi * xi; return math.sqrt(2 * np.pi) * (z ** 4 - 6 * z ** 2 + 3) * np.exp(-z * z / 2)
def Phi(x): return x ** 4 * np.exp(-x * x / 2)
I, Jx = np.triu_indices(len(Q), 1); p1 = Q[I]; p2 = Q[Jx]; D = p1.astype(float) * p2
chi2 = np.array([(1 if p % 8 in (1, 7) else -1) for p in p1]) * np.array([(1 if p % 8 in (1, 7) else -1) for p in p2])
Den = 0.0
for a in range(1, int(math.sqrt(7.5 * M)) + 2, 2):
    mu = int(mobius(a))
    if mu: b = np.arange(1, int(7.5 * M / a / a) + 2, 2); Den += mu * Phi(a * a * b / M).sum()
W2 = (Q ** -0.5).sum() ** 2 - (1 / Q).sum()
BINS = [10, 30, 100, 300, 1000, 3000, 10000, 30000, 10**9]
tot_sq = tot_ns = tot_ex = tot_dg = 0.0; nsbins_tot = np.zeros(len(BINS))
for a in range(1, AMAX + 1, 2):
    mu = int(mobius(a))
    if mu == 0: continue
    ok = (p1 % a != 0) & (p2 % a != 0) if a > 1 else np.ones(len(D), dtype=bool)
    # exact k-side
    b = np.arange(1, int(7.5 * M / a / a) + 2, 2); w = Phi(a * a * b / M); S = np.zeros(len(b)); N1 = np.zeros(len(b))
    for p in Q:
        if a % int(p) == 0: continue
        v = tabs[int(p)][b % p].astype(float); S += v; N1 += (v != 0)
    ex = 2 * (w * (S * S - N1)).sum() / 2  # sum over ordered pairs = 2 * unordered; pairs below are unordered -> factor 2 applied below
    # dual side: n up to where Fh negligible: xi = nM/(a^2 D) <= 1.3 -> n <= 1.3 a^2 D/M, for the /2 term n <= 2.6 a^2 D/M
    NMAX = int(2.6 * a * a * D.max() / M) + 2
    sq = 0.0; ns = 0.0; nsb = np.zeros(len(BINS)); CH = max(1, 4_000_000 // len(D))
    for lo in range(1, NMAX + 1, CH):
        n = np.arange(lo, min(lo + CH, NMAX + 1)); chi = np.ones((len(n), 1)) * 0  # placeholder
        c1 = tabs_get = None
        X1 = np.stack([tabs[int(p)][n % p] for p in Q]).astype(np.int8)  # (nprimes, len n)
        # chi_D(n) = X1[i] * X1[j]
        chiD = X1[I].astype(float) * X1[Jx].astype(float)              # (pairs, n) -- memory: pairs*CH*8
        xi = np.outer(1 / (a * a * D), n) * M
        wgt = (M / (a * a * np.sqrt(D)))[:, None] * (Fh(xi) - (chi2[:, None] / 2) * Fh(xi / 2))
        val = (chiD * wgt)[ok]                                           # (pairs ok, n)
        issq = np.zeros(len(n), dtype=bool); r = np.sqrt(n).astype(int); issq[(r * r == n)] = True
        sq += val[:, issq].sum(); nsv = val[:, ~issq].sum(axis=0); nn = n[~issq]
        for bi, (lo_, hi_) in enumerate(zip([0] + BINS[:-1], BINS)): nsb[bi] += nsv[(nn > lo_) & (nn <= hi_)].sum()
        ns += nsv.sum()
    # diagonal part of the non-square dual sum: -(sum over p of the p = p' term), chi_{p^2}(n) = 1_{p not | n}, chi(2) = 1
    dg = 0.0
    for p in Q:
        if a % int(p) == 0: continue
        NM = int(2.6 * a * a * p * p / M) + 2; n = np.arange(1, NM + 1); r = np.sqrt(n).astype(int); nsq = (r * r != n) & (n % p != 0)
        xi = n[nsq] * M / (a * a * p * p); dg += (M / (a * a * p)) * 2 * (Fh(xi) - 0.5 * Fh(xi / 2)).sum()
    ex *= 2; sq *= 4; ns *= 4; nsb *= 4; dg *= -2   # ordered pairs; dual: n and -n (even character); diag enters with minus sign
    print('        a = %2d: R_diag = %+9.4f   R_C = ns - R_diag = %+9.4f' % (a, dg / Den, (ns - dg) / Den), flush=True)
    tot_dg += mu * dg / Den
    print('a = %2d mu = %+d: exact %+9.4f  dual squares %+9.4f  dual non-squares %+9.4f  (sq+ns-exact = %+.4f)   ns by n: ' % (a, mu, ex / Den, sq / Den, ns / Den, (sq + ns - ex) / Den) + ' '.join('<=%g:%+.3f' % (h, x / Den) for h, x in zip(BINS, nsb)), flush=True)
    tot_sq += mu * sq / Den; tot_ns += mu * ns / Den; tot_ex += mu * ex / Den; nsbins_tot += mu * nsb / Den
print('P = %d u = %.2f a <= %d: sum mu*exact %+9.4f  sum mu*squares %+9.4f  sum mu*non-squares %+9.4f  (= %+.4f kernel units /W^2 = %.3f)' % (P, u, AMAX, tot_ex, tot_sq, tot_ns, tot_ns / W2, W2))
print('   sum mu*R_diag = %+9.4f  sum mu*R_C = %+9.4f' % (tot_dg, tot_ns - tot_dg))
print('   non-squares by n (alternating sum over a): ' + ' '.join('<=%g:%+.3f' % (h, x) for h, x in zip(BINS, nsbins_tot)))
