# Exact Poisson decomposition of the self-dual cell: pair term over odd squarefree k with window Phi_4(k/M), primes p, p' = 1 mod 4 in [lo, hi) M.
#   G(N) = sum_{k odd sqfree} Phi(k/M) (k/N),  N = p p',  = sum_{a odd, (a,N)=1} mu(a) H(N, M/a^2),  H(N, L) = sum_{m odd >= 1} Phi(m/L) (m/N)
#   Poisson (chi_N even primitive, Gauss sum sqrt N):  H(N, L) = (L/(4 sqrt N)) [ sum_{n in Z} chi(n) Phihat(L n/N) - chi(2) sum_{n odd} chi(n) Phihat(L n/(2N)) ]
#   squares n = +-j^2 -> (C), nonsquares -> (D); profile of the a = 1 (and a = 3) nonsquare part in n/x, x = sqrt N.
import sys, math, numpy as np; from sympy import primerange, mobius
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic'); from kern_m import build
M = float(sys.argv[1]); lo, hi = float(sys.argv[2]), float(sys.argv[3]); A_LIST = [int(x) for x in sys.argv[4].split(',')]; AMAXC = int(sys.argv[5]) if len(sys.argv) > 5 else int(math.sqrt(5 * M))
K = build(4)
def Phihat(xi):  # FT of x^4 e^{-x^2/2}: sqrt(2pi) e^{-z^2/2} (z^4 - 6 z^2 + 3), z = 2 pi xi
    z = 2 * math.pi * np.asarray(xi, float); return math.sqrt(2 * math.pi) * np.exp(-z * z / 2) * (z ** 4 - 6 * z * z + 3)
Phi = lambda x: x ** 4 * np.exp(-x * x / 2)
Q = np.array([p for p in primerange(int(lo * M), int(hi * M) + 1) if p % 4 == 1]); nq = len(Q)
chi2 = np.array([1 if p % 8 in (1, 7) else -1 for p in Q])          # (2/p)
# Den
KMAX = int(7.5 * M) + 1; Den = 0.0
for s in range(1, KMAX + 1, 300000):
    e = min(s + 300000, KMAX + 1); k = np.arange(s, e); sq = np.ones(e - s, dtype=bool)
    for d in range(2, int(math.isqrt(e)) + 1): sq[(-s) % (d * d)::d * d] = False
    k = k[sq & (k % 2 == 1)]; Den += Phi(k / M).sum()
print('M = %.0f, bin [%.2f, %.2f): %d primes, Den = %.3f (2 M F0/pi^2 = %.3f)' % (M, lo, hi, nq, Den, 2 * M * K['F0'] / math.pi ** 2))
Qf = Q.astype(float); D = np.outer(Qf, Qf); np.fill_diagonal(D, 0.0); m = D > 0; Dm = D[m]; W2 = (Dm ** -0.5).sum()
kernB = -(Dm ** -0.5 * K['Ks'](np.sqrt(Dm / M))).sum()
print('(B) kernel law (Ks only): %+.4f   W2 = %.4f  -> kernel in kernel units %+.4f' % (kernB, W2, kernB / W2))
# ---- (C) square-dual part, exact finite Moebius sum, tabulated on a J grid for the two parts (same, odd)
MU = [(a, int(mobius(a))) for a in range(1, AMAXC + 1, 2) if mobius(a) != 0]
def Csq(N, a):  # square part of H(N, M/a^2) : (L/(4 sqrt N)) [ 2 sum_{j>=1} Phihat(L j^2/N) - chi2 * 2 sum_{j odd} Phihat(L j^2/(2N)) ]  (chi2 applied by caller)
    L = M / a / a; jmax = int(math.sqrt(1.3 * N / L)) + 2; j = np.arange(1, jmax + 1, dtype=float)
    same = 2 * Phihat(L * j * j / N).sum() - math.sqrt(N / L) * K['FH0']; jo = j[::2]; odd = 2 * Phihat(L * jo * jo / (2 * N)).sum() - 0.5 * math.sqrt(2 * N / L) * K['FH0']
    return (L / (4 * math.sqrt(N))) * same, (L / (4 * math.sqrt(N))) * odd
Jg = np.exp(np.linspace(math.log(Dm.min() / M) / 2 - 0.01, math.log(Dm.max() / M) / 2 + 0.01, 300)); Cs = np.zeros(300); Co = np.zeros(300)
for i, J in enumerate(Jg):
    N = J * J * M
    for a, mu in MU:
        s_, o_ = Csq(N, a); Cs[i] += mu * s_; Co[i] += mu * o_
Jp = np.sqrt(Dm / M); X2 = np.outer(chi2, chi2)[m]
C_same = np.interp(Jp, Jg, Cs * np.sqrt(Jg * Jg * M)) / np.sqrt(Dm); C_odd = np.interp(Jp, Jg, Co * np.sqrt(Jg * Jg * M)) / np.sqrt(Dm)
C_tot = (C_same - X2 * C_odd).sum() / Den
print('(C\') kernel-type square-dual part, continuous part subtracted per a (finite Moebius sum a <= %d, coprimality of j ignored): same %+.4f, odd(chi2-weighted) %+.4f, total %+.4f  -> vs (B): ratio %.4f' % (AMAXC, C_same.sum() / Den, -(X2 * C_odd).sum() / Den, C_tot, C_tot / kernB))
# ---- identity check on 3 pairs: direct m-sum of H vs Poisson (squares + nonsquares), a = 1 and 3
def Hdirect(N, a, p, pp):
    L = M / a / a; mm = np.arange(1, int(7.0 * L) + 2, 2); 
    def leg(p):
        t = -np.ones(p, dtype=np.int8); t[0] = 0; t[(np.arange(1, p) ** 2) % p] = 1; return t
    chi = leg(p)[mm % p].astype(float) * leg(pp)[mm % pp].astype(float); return (Phi(mm / L) * chi).sum()
def Hpoisson(N, a, p, pp, c2):
    L = M / a / a; nmax = int(2.6 * N / L) + 2; n = np.arange(1, nmax + 1)
    def leg(p):
        t = -np.ones(p, dtype=np.int8); t[0] = 0; t[(np.arange(1, p) ** 2) % p] = 1; return t
    chi = leg(p)[n % p].astype(float) * leg(pp)[n % pp].astype(float)
    same = 2 * (chi * Phihat(L * n / N)).sum(); odd = 2 * (chi[::2] * Phihat(L * n[::2] / (2 * N))).sum()
    return (L / (4 * math.sqrt(N))) * (same - c2 * odd)
for (i, j) in [(0, 1), (nq // 2, nq // 2 + 3), (nq - 1, nq - 5)]:
    p, pp = int(Q[i]), int(Q[j]); N = p * pp; c2 = chi2[i] * chi2[j]
    for a in (1, 3):
        print('   identity check p=%d p\'=%d a=%d: direct %+.6f  poisson %+.6f' % (p, pp, a, Hdirect(N, a, p, pp), Hpoisson(N, a, p, pp, c2)))
# ---- (E) nonsquare profile for the a in A_LIST
edges = np.array([0, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0]); nb = len(edges) - 1
for a in A_LIST:
    L = M / a / a; nmax = int(2.6 * Dm.max() / L) + 2; n = np.arange(1, nmax + 1); issq = np.zeros(nmax + 1, dtype=bool); issq[np.arange(1, int(math.isqrt(nmax)) + 1) ** 2] = True
    nonsq = ~issq[1:]; odd = (n % 2 == 1)
    tabs = []
    for p in Q:
        t = -np.ones(int(p), dtype=np.int8); t[0] = 0; t[(np.arange(1, int(p)) ** 2) % int(p)] = 1; tabs.append(t[n % int(p)])
    tabs = np.array(tabs)  # nq x nmax int8
    prof = np.zeros(nb); tot = 0.0
    for i in range(nq):
        p = Qf[i]; selall = np.flatnonzero(np.arange(nq) != i)
        for c0 in range(0, len(selall), 40):
            sel = selall[c0:c0 + 40]; ppv = Qf[sel]; N = p * ppv; c2 = chi2[i] * chi2[sel]
            chi = (tabs[i][None, :] * tabs[sel]).astype(np.float32)
            mf = (0.5 / np.sqrt(n)).astype(np.float32); ph_same = Phihat(L * n[None, :] / N[:, None]).astype(np.float32); ph_odd = Phihat(L * n[None, :] / (2 * N[:, None])).astype(np.float32)
            w_same = ph_same * nonsq[None, :]; mf_same = ph_same * mf[None, :]
            w_odd = (ph_odd * (nonsq & odd)[None, :]) * c2[:, None]; mf_odd = (ph_odd * (odd * mf)[None, :]) * c2[:, None]
            val = (L / (4 * np.sqrt(N)))[:, None].astype(np.float32) * 2 * (chi * (w_same - w_odd) + (mf_same - mf_odd))
            ratio = n[None, :] / np.sqrt(N)[:, None]; b = np.digitize(ratio, edges) - 1
            for bi in range(nb): prof[bi] += val[b == bi].sum(dtype=np.float64)
            tot += val.sum(dtype=np.float64)
        if a > 1 and i % 50 == 0: print('      a=%d progress %d/%d' % (a, i, nq), flush=True)
    print('(E) a = %d nonsquare-dual part plus mean field (= H_a - C\'_a): total %+.4f (kernel units %+.4f); profile in n/x (kernel units):' % (a, tot / Den, tot / Den / W2))
    for bi in range(nb): print('      n/x in [%.2f, %.2f): %+.4f' % (edges[bi], edges[bi + 1], prof[bi] / Den / W2))
