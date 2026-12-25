# per-modulus check of G_k = (4/(kP)) sum_{gcd(m,k)>1, m<=half} X(m)^2 against 1 - phi(k)/k (equidistribution of the Parseval mass)
import numpy as np, math, sys
sys.path.insert(0, '/home/bas/praime/writeup/code/study/knots/z_primedual')
from sympy import primerange
from common import spf_sieve, odd_squarefree, factor
x1, x2, nk = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
xc = (x1 * x2) ** 0.5
primes = np.array([p for p in primerange(x1, x2) if p % 4 == 1], dtype=np.int64); P = len(primes)
spf = spf_sieve(int(1.1 * xc) + 2)
ks = odd_squarefree(int(0.9 * xc), int(1.1 * xc), spf); pool = ks[ks % 4 == 1]
kk = np.sort(np.random.default_rng(5).choice(pool, nk, replace=False))
G = []; F = []; Garc = []
for k in kk:
    k = int(k); half = (k - 1) // 2
    cnt = np.bincount(primes % k, minlength=k).astype(np.float64)
    X = np.conj(np.fft.fft(cnt)).real[1:half + 1]
    m = np.arange(1, half + 1); g = np.gcd(m, k) > 1
    G.append(4.0 / (k * P) * (X[g] ** 2).sum()); F.append(1 - math.prod(1 - 1 / q for q in factor(k, spf)))
    # part of G from the arc (0,1): m <= 400 with gcd > 1
    Garc.append(4.0 / (k * P) * (X[g & (m <= 400)] ** 2).sum())
G = np.array(G); F = np.array(F); Garc = np.array(Garc)
A = np.vstack([F, np.ones_like(F)]).T; sl, ic = np.linalg.lstsq(A, G, rcond=None)[0]
print(f"cell [{x1},{x2}) nk={nk}: mean G = {G.mean():.4f} ± {G.std()/math.sqrt(nk):.4f}, mean (1-phi/k) = {F.mean():.4f}, Euler product 0.1547; corr = {np.corrcoef(G,F)[0,1]:.3f}, slope = {sl:.3f}, intercept = {ic:.4f}; arc(0,1) part of G (m<=400, gcd>1) = {Garc.mean():.4f}")
for lo, hi in ((0, 0.1), (0.1, 0.2), (0.2, 0.3), (0.3, 1)):
    s = (F >= lo) & (F < hi)
    if s.sum() > 5: print(f"   1-phi/k in [{lo},{hi}): n={s.sum()}, mean(1-phi/k)={F[s].mean():.4f}, mean G={G[s].mean():.4f} ± {G[s].std()/math.sqrt(s.sum()):.4f}")
