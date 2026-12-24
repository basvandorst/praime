# Bridge check (exploratory, not registered): correlation between T_k (prime sum p = 1 mod 4, p <= P, weight p^{-1/2}) and
# Lam_k = (1/2)[log|L(1/2, chi_D)| + log|L(1/2, chi_{-4D})|] with D = k or -k chosen = 1 mod 4 (so chi_D(p) = (p/k) for p = 1 mod 4), over odd squarefree k in the window u = 1.0.
import sys, math, numpy as np, cypari2
pari = cypari2.Pari(); pari.allocatemem(400_000_000)
P0 = int(sys.argv[1]); u = float(sys.argv[2]); KMAX_FRAC = float(sys.argv[3]) if len(sys.argv) > 3 else 4.0
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
Q = np.nonzero(s)[0]; Q = Q[Q % 4 == 1]; P = int(Q[-1]); M = P ** u; KMAX = int(KMAX_FRAC * M)
tabs = []
for p in Q:
    t = -np.ones(p, dtype=np.int8); t[0] = 0; r = (np.arange(1, p) ** 2) % p; t[r] = 1; tabs.append(t)
k = np.arange(3, KMAX + 1, 2); sq = np.ones(len(k), dtype=bool)
for d in range(3, int(math.isqrt(KMAX)) + 1, 2): sq[(k % (d * d)) == 0] = False
k = k[sq]
T = np.zeros(len(k))
for p, t in zip(Q, tabs): T += t[k % p] / math.sqrt(p)
w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2)
Lam = np.zeros(len(k))
for i, kk in enumerate(k):
    kk = int(kk); D = kk if kk % 4 == 1 else -kk
    v1 = pari.lfun(pari('Mod(1,1)') if False else pari.znchar if False else None, 0) if False else None
    L1 = float(abs(pari.lfun(pari('x^2 - %d' % D) if D % 4 == 1 and D > 0 else pari('x^2 - %d' % D), 0.5))) if False else None
    # Kronecker characters via lfuncreate of the discriminant: lfuncreate(D) gives L(s, chi_D) for a fundamental discriminant D
    L1 = abs(float(pari.lfun(pari.lfuncreate(D), 0.5)))
    L2 = abs(float(pari.lfun(pari.lfuncreate(-4 * D), 0.5)))
    Lam[i] = 0.5 * (math.log(L1) + math.log(L2)) if L1 > 0 and L2 > 0 else np.nan
ok = ~np.isnan(Lam); w = w[ok]; T = T[ok]; Lam = Lam[ok]
mT = (w * T).sum() / w.sum(); mL = (w * Lam).sum() / w.sum()
vT = (w * (T - mT)**2).sum() / w.sum(); vL = (w * (Lam - mL)**2).sum() / w.sum(); cov = (w * (T - mT) * (Lam - mL)).sum() / w.sum()
print('P = %d, u = %.2f, M = %.0f, conductors used = %d (KMAX = %d)' % (P, u, M, ok.sum(), KMAX))
print('Var(T) = %.5f, Var(Lam) = %.5f, Cov = %.5f, corr = %.4f, regression slope Lam on T = %.4f, mean Lam = %.4f' % (vT, vL, cov, cov / math.sqrt(vT * vL), cov / vT, mL), flush=True)
