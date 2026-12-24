# Per-Moebius-index decomposition of the self-dual cell: T_a = sum_pairs (H_a - C'_a) / Den / W2 for odd squarefree a, where H_a = sum_{m odd} Phi(a^2 m / M) (m/N) (direct),
# C'_a = kernel-type square part of the Poisson dual (continuous part subtracted). Sum_a mu(a) T_a = (A - C')/W2 = f exactly. Shows how the Moebius sum converges.
import sys, math, numpy as np; from sympy import primerange, mobius
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic'); from kern_m import build
M = float(sys.argv[1]); lo, hi = float(sys.argv[2]), float(sys.argv[3]); AMAX = int(sys.argv[4]); K = build(4)
Phi = lambda x: x ** 4 * np.exp(-x * x / 2)
def Phihat(xi):
    z = 2 * math.pi * np.asarray(xi, float); return math.sqrt(2 * math.pi) * np.exp(-z * z / 2) * (z ** 4 - 6 * z * z + 3)
Q = np.array([p for p in primerange(int(lo * M), int(hi * M) + 1) if p % 4 == 1]); nq = len(Q); Qf = Q.astype(float)
chi2 = np.array([1 if p % 8 in (1, 7) else -1 for p in Q])
KMAX = int(7.5 * M) + 1; Den = 0.0
for s in range(1, KMAX + 1, 300000):
    e = min(s + 300000, KMAX + 1); k = np.arange(s, e); sq = np.ones(e - s, dtype=bool)
    for d in range(2, int(math.isqrt(e)) + 1): sq[(-s) % (d * d)::d * d] = False
    k = k[sq & (k % 2 == 1)]; Den += Phi(k / M).sum()
D = np.outer(Qf, Qf); np.fill_diagonal(D, 0.0); msk = D > 0; Dm = D[msk]; W2 = (Dm ** -0.5).sum(); X2 = np.outer(chi2, chi2)[msk]
def Cprime(N, a):
    L = M / a / a; jmax = int(math.sqrt(1.3 * N / L)) + 2; j = np.arange(1, jmax + 1, dtype=float)
    same = 2 * Phihat(L * j * j / N).sum() - math.sqrt(N / L) * K['FH0']; jo = j[::2]; odd = 2 * Phihat(L * jo * jo / (2 * N)).sum() - 0.5 * math.sqrt(2 * N / L) * K['FH0']
    return (L / (4 * math.sqrt(N))) * same, (L / (4 * math.sqrt(N))) * odd
tabs = {}
for p in Q:
    t = -np.ones(int(p), dtype=np.int8); t[0] = 0; t[(np.arange(1, int(p)) ** 2) % int(p)] = 1; tabs[int(p)] = t
print('M = %.0f, bin [%.2f,%.2f): %d primes, W2 = %.4f, Den = %.3f' % (M, lo, hi, nq, W2, Den))
print('%4s %3s %12s %12s %12s %12s %12s %12s' % ('a', 'mu', 'H_a/Den/W2', 'mf_a/Den/W2', "C'_a/Den/W2", "T'_a", "cum mu*T'", 'p/k at a'))
npairs = int(msk.sum())
cum = 0.0
for a in range(1, AMAX + 1, 2):
    mu = int(mobius(a))
    if mu == 0: continue
    L = M / a / a; mm = np.arange(1, int(7.0 * L) + 2, 2); w = Phi(mm / L)
    # H_a: sum over ordered pairs, (a, N) = 1 required (a odd squarefree, primes > a here)
    V = np.array([tabs[int(p)][mm % int(p)].astype(np.float32) for p in Q])   # nq x len(mm)
    VW = V * w[None, :].astype(np.float32); Hmat = VW @ V.T; np.fill_diagonal(Hmat, 0.0); Ha = Hmat.sum(dtype=np.float64)
    # C'_a on a J grid
    Jg = np.exp(np.linspace(math.log(Dm.min() / M) / 2 - 0.01, math.log(Dm.max() / M) / 2 + 0.01, 200)); cs = np.zeros(200); co = np.zeros(200)
    for i, J in enumerate(Jg): cs[i], co[i] = Cprime(J * J * M, a)
    Jp = np.sqrt(Dm / M); Ca = (np.interp(Jp, Jg, cs * np.sqrt(Jg * Jg * M)) / np.sqrt(Dm)).sum() - (X2 * np.interp(Jp, Jg, co * np.sqrt(Jg * Jg * M)) / np.sqrt(Dm)).sum()
    jj = np.arange(1, int(math.sqrt(7.0 * L)) + 2, 2, dtype=float); mfa = Phi(a * a * jj * jj / M).sum() * npairs   # m-side squares m = j^2 (odd), (m/N) = 1
    Ta = (Ha - mfa - Ca) / Den / W2; cum += mu * Ta
    print('%4d %3d %12.4f %12.4f %12.4f %12.4f %12.4f %12.3f' % (a, mu, Ha / Den / W2, mfa / Den / W2, Ca / Den / W2, Ta, cum, 0.55 * M / (2 * L)), flush=True)
