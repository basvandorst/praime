import sys, numpy as np, sympy, time
x = int(sys.argv[1]); M = float(sys.argv[2]); tag = sys.argv[3]
primes = [p for p in sympy.primerange(x, 2*x) if p % 4 == 1]
N = len(primes)
tables = []
for p in primes:
    t = -np.ones(p, dtype=np.int8); t[0] = 0
    t[(np.arange(1, p, dtype=np.int64)**2) % p] = 1
    tables.append(t)
K = int(4*M)
# odd squarefree mask
sf = np.ones(K+1, dtype=bool); sf[0] = False; sf[0::2] = False
for q in sympy.primerange(3, int(K**0.5)+1):
    sf[q*q::q*q] = False
# block boundaries at equal weight mass of r^4 e^{-r^2/2} over r in (0,4]
r = np.linspace(0, 4, 400001); dens = r**4*np.exp(-r*r/2); cum = np.cumsum(dens); cum /= cum[-1]
B = 8
bounds = [0.0] + [r[np.searchsorted(cum, j/B)] for j in range(1, B)] + [4.0]
bounds = [int(b*M) for b in bounds]; bounds[-1] = K
acc = np.zeros((B, 5))  # weight sums of S^0..S^4
chunk = 1 << 20
t0 = time.time()
for b in range(B):
    lo, hi = bounds[b], bounds[b+1]
    for s in range(lo+1, hi+1, chunk):
        e = min(s+chunk, hi+1)
        k = np.arange(s, e, dtype=np.int64)
        m = sf[s:e]
        k = k[m]
        if k.size == 0: continue
        w = (k/M)**4*np.exp(-(k/M)**2/2)
        S = np.zeros(k.size, dtype=np.int32)
        for p, t in zip(primes, tables):
            S += t[k % p]
        Sf = S.astype(np.float64)
        for j in range(5):
            acc[b, j] += np.dot(w, Sf**j)
def stats(a):
    W = a[0]; m = a[1:]/W
    mu = m[0]; m2 = m[1]-mu**2
    m4 = m[3] - 4*mu*m[2] + 6*mu**2*m[1] - 3*mu**4
    return np.array([m2/N, (m4-3*m2**2)/N**2, mu])
full = stats(acc.sum(0))
jk = np.array([stats(acc.sum(0)-acc[b]) for b in range(B)])
se = np.sqrt((B-1)/B*((jk-jk.mean(0))**2).sum(0))
Wick = 3*(full[0]**2-1)
print(f"{tag} x={x} M={M:.3g} N={N} K={K} time={time.time()-t0:.0f}s")
print(f"  mean/sqrtN={full[2]/N**0.5:.3f}  m2/N={full[0]:.4f}+-{se[0]:.4f}  kappa4_c/N^2={full[1]:.4f}+-{se[1]:.4f}  Wick W={Wick:.4f}")
print("  blocks kappa4/N^2:", " ".join(f"{stats(acc[b])[1]:.3f}" for b in range(B)))
