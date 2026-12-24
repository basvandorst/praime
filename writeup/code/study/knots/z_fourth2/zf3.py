import sys, numpy as np, sympy, time
x = int(sys.argv[1]); M = float(sys.argv[2]); tag = sys.argv[3]
rng = np.random.default_rng(12345)
primes = [p for p in sympy.primerange(x, 2*x) if p % 4 == 1]
N = len(primes); Bt = int(sys.argv[4]) if len(sys.argv)>4 else 200
tables = []
for p in primes:
    t = -np.ones(p, dtype=np.int8); t[0] = 0
    t[(np.arange(1, p, dtype=np.int64)**2) % p] = 1
    tables.append(t)
K = int(4*M)
sf = np.ones(K+1, dtype=bool); sf[0] = False; sf[0::2] = False
for q in sympy.primerange(3, int(K**0.5)+1):
    sf[q*q::q*q] = False
# bootstrap weights: row 0 = original
W = np.zeros((Bt+1, N), dtype=np.float32); W[0] = 1
for b in range(1, Bt+1):
    idx = rng.integers(0, N, N); np.add.at(W[b], idx, 1)
acc = np.zeros((Bt+1, 5))  # weighted sums of S^0..S^4
# four-distinct decomposition pieces (original sample only): sum_k w (sum_p chi)^4 decomposed via power sums
# P_j(k) = sum_p chi_p(k)^j: chi^2 = 1 (k coprime to p; k<=4M < p^2 possible? k could equal multiple of p: chi=0). Track exact power sums.
pw = np.zeros(5)  # weighted sums of: S^4, S^2*P2, P2^2, S*P3, P4  (needed for the four-distinct term)
chunk = 1 << 17
t0 = time.time()
for s in range(1, K+1, chunk):
    e = min(s+chunk, K+1)
    k = np.arange(s, e, dtype=np.int64); m = sf[s:e]; k = k[m]
    if k.size == 0: continue
    w = (k/M)**4*np.exp(-(k/M)**2/2)
    chi = np.empty((N, k.size), dtype=np.int8)
    for i, (p, t) in enumerate(zip(primes, tables)):
        chi[i] = t[k % p]
    chif = chi.astype(np.float32)
    S = W @ chif  # (Bt+1, n)
    for j in range(5):
        acc[:, j] += (S.astype(np.float64)**j) @ w
    S0 = S[0].astype(np.float64)
    P2 = (chif**2).sum(0).astype(np.float64); P3 = (chif**3).sum(0).astype(np.float64); P4 = (chif**4).sum(0).astype(np.float64)
    pw += [np.dot(w, S0**4), np.dot(w, S0**2*P2), np.dot(w, P2**2), np.dot(w, S0*P3), np.dot(w, P4)]
Wsum = acc[0, 0]
def stats(a, wrow):
    s2 = float((wrow.astype(np.float64)**2).sum()); s4 = float((wrow.astype(np.float64)**4).sum())
    Wt = a[0]; m = a[1:]/Wt
    mu = m[0]; m2 = m[1]-mu**2
    m4 = m[3] - 4*mu*m[2] + 6*mu**2*m[1] - 3*mu**4
    return np.array([m2/s2, (m4-3*m2**2+2*s4)/N, mu])
full = stats(acc[0], W[0]); boots = np.array([stats(acc[b], W[b]) for b in range(1, Bt+1)])
se = boots.std(0)
# four-distinct term: sum over ordered distinct quadruples = S^4 - 6 S^2 P2 + 3 P2^2 + 8 S P3 - 6 P4
fd = (pw[0] - 6*pw[1] + 3*pw[2] + 8*pw[3] - 6*pw[4])/Wsum
pair_sq = (3*pw[2] - 3*pw[4])/Wsum  # 3 * sum_{p!=p'} chi_p^2 chi_p'^2  (ordered pairs) : Gaussian-type diagonal
print(f"{tag} x={x} M={M:.3g} N={N} K={K} time={time.time()-t0:.0f}s")
print(f"  mean/sqrtN={full[2]/N**0.5:.3f}  m2/N={full[0]:.4f}+-{se[0]:.4f}  X={full[1]:.4f}+-{se[1]:.4f}")
print(f"  raw m4/N^2={acc[0,4]/Wsum/N**2:.4f}  four-distinct/N={fd/N:.4f}  3*pairsq/N^2={pair_sq/N**2:.4f}  P4/N={pw[4]/Wsum/N:.4f}  6*S2P2-...: S2P2/N^2={pw[1]/Wsum/N**2:.4f} SP3/N={pw[3]/Wsum/N:.4f}")
