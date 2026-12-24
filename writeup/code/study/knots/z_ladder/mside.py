# m-side (family second moment) form of the Moebius ladder T'_a of KNOTS 9ff.
#   H_a - mf_a = sum_{m odd nonsquare} Phi(m/L_a) [S_m^2 - pi_m],  S_m = sum_{p in bin, p = 1 mod 4} (m/p) = sum_p (p/m),  pi_m = #{p : p does not divide m}
#   T'_a = (H_a - mf_a - C'_a)/(Den W^2),  C'_a = kernel-law (square-dual Euler-Maclaurin) part, copied from pera2.py.
# Also: the variance profile delta(m) = (S_m^2 - pi_m)/pi_m binned in u = log Pbar / log m, and the RMT saturation prediction min(1, 1/u) - 1.
import sys, math, numpy as np; from sympy import primerange, mobius, factorint
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic'); from kern_m import build
M = float(sys.argv[1]); lo, hi = float(sys.argv[2]), float(sys.argv[3]); ALIST = [int(x) for x in sys.argv[4].split(',')]
K = build(4)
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
D = np.outer(Qf, Qf); np.fill_diagonal(D, 0.0); msk = D > 0; Dm = D[msk]; W2 = (Dm ** -0.5).sum(); X2 = np.outer(chi2, chi2)[msk]; npairs = int(msk.sum())
print('M = %.0f, bin [%.2f,%.2f): %d primes, W2 = %.4f, Den = %.3f, Den*W2 = %.2f' % (M, lo, hi, nq, W2, Den, Den * W2))
# ---- S_m, pi_m for all odd m <= 7.5 M
mm = np.arange(1, KMAX + 1, 2); S = np.zeros(len(mm), dtype=np.int32); PI = np.zeros(len(mm), dtype=np.int32)
for p in Q:
    p = int(p); t = -np.ones(p, dtype=np.int8); t[0] = 0; t[(np.arange(1, p) ** 2) % p] = 1; v = t[mm % p]; S += v; PI += (v != 0)
issq = np.zeros(KMAX + 1, dtype=bool); issq[np.arange(1, math.isqrt(KMAX) + 1) ** 2] = True; nonsq = ~issq[mm]
E2 = S.astype(float) ** 2 - PI    # S_m^2 - pi_m  (= sum_{p != p'} (m/p)(m/p'))
print('check squares: max |S_m^2 - pi_m - pi_m(pi_m-1)| over squares =', np.abs(E2[~nonsq] - PI[~nonsq] * (PI[~nonsq] - 1.0)).max())
def Cprime(N, a):
    L = M / a / a; jmax = int(math.sqrt(1.3 * N / L)) + 2; j = np.arange(1, jmax + 1, dtype=float)
    same = 2 * Phihat(L * j * j / N).sum() - math.sqrt(N / L) * K['FH0']; jo = j[::2]; odd = 2 * Phihat(L * jo * jo / (2 * N)).sum() - 0.5 * math.sqrt(2 * N / L) * K['FH0']
    return (L / (4 * math.sqrt(N))) * same, (L / (4 * math.sqrt(N))) * odd
def Ca_of(a):
    Jg = np.exp(np.linspace(math.log(Dm.min() / M) / 2 - 0.01, math.log(Dm.max() / M) / 2 + 0.01, 200)); cs = np.zeros(200); co = np.zeros(200)
    for i, J in enumerate(Jg): cs[i], co[i] = Cprime(J * J * M, a)
    Jp = np.sqrt(Dm / M)
    return (np.interp(Jp, Jg, cs * np.sqrt(Jg * Jg * M)) / np.sqrt(Dm)).sum() - (X2 * np.interp(Jp, Jg, co * np.sqrt(Jg * Jg * M)) / np.sqrt(Dm)).sum()
Pbar = Qf.mean(); logP = math.log(Pbar)
# squarefree kernel m0 of each odd m (conductor of (./m) on primes not dividing m), via sieve
m0 = mm.copy()
for d in range(3, math.isqrt(KMAX) + 1, 2):
    d2 = d * d; idx = np.flatnonzero(m0 % d2 == 0)
    while len(idx):
        m0[idx] //= d2; idx = idx[m0[idx] % d2 == 0]
u_m = logP / np.log(mm.astype(float))                 # modulus itself
u_c = logP / np.log(2.0 * m0.astype(float))          # geometric mean of the two conductors m0 and 4 m0
u_0 = logP / np.log(m0.astype(float))                # conductor m0 only
sat = lambda u: np.minimum(1.0, 1.0 / u) - 1.0
print('%4s %3s %10s %10s %10s %10s | %10s %10s %10s' % ('a', 'mu', '(H-mf)/DW2', "C'_a/DW2", "T'_a", 'ref 9ff', 'RMT(u_m)', 'RMT(u_c)', 'RMT(u_0)'))
REF = {1: 0.7808, 3: -0.1176, 5: -0.2982, 7: -0.2272, 11: -0.1403, 13: -0.1160, 15: -0.0841, 17: -0.0644, 19: -0.0531}
rows = []
for a in ALIST:
    mu = int(mobius(a)); L = M / a / a; w = Phi(mm / L) * nonsq
    # (a, N) = 1 is automatic (primes > a); but H_a in pera2 sums all odd m: identical
    Hmf = (w * E2).sum(); Ca = Ca_of(a); DW = Den * W2
    preds = [(w * PI * sat(u)).sum() / DW - Ca / DW for u in (u_m, u_c, u_0)]
    print('%4d %3d %10.4f %10.4f %10.4f %10.4f | %10.4f %10.4f %10.4f' % (a, mu, Hmf / DW, Ca / DW, (Hmf - Ca) / DW, REF.get(a, float('nan')), *preds), flush=True)
    rows.append((a, mu, Hmf / DW, Ca / DW, (Hmf - Ca) / DW, *preds))
np.save('rows.npy', np.array(rows))
# ---- variance profile delta(m) binned in log m (nonsquare odd m), weights pi_m
edges = np.exp(np.linspace(math.log(3), math.log(KMAX), 25))
print('\nvariance profile: bin in m, u_m = log Pbar/log m at centre, <delta> = sum(S^2 - pi)/sum(pi), RMT sat min(1,1/u)-1 with u_m, u_c; count')
for i in range(len(edges) - 1):
    sel = nonsq & (mm >= edges[i]) & (mm < edges[i + 1])
    if sel.sum() == 0: continue
    d = E2[sel].sum() / PI[sel].sum(); uc = logP / math.log(math.sqrt(edges[i] * edges[i + 1]))
    rm = (PI[sel] * sat(u_m[sel])).sum() / PI[sel].sum(); rc = (PI[sel] * sat(u_c[sel])).sum() / PI[sel].sum()
    print('  m in [%7.0f, %7.0f)  u=%.3f  <delta>=%+.4f  sat(u_m)=%+.4f  sat(u_c)=%+.4f  n=%d  (in kernel units of pi/Pbar: delta/(pi/P) = %+.3f)' % (edges[i], edges[i + 1], uc, d, rm, rc, sel.sum(), d / (nq / Pbar)))
np.savez('mside.npz', mm=mm, S=S, PI=PI, m0=m0, Q=Q)
