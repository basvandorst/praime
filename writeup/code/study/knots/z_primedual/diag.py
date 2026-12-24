import numpy as np, math, sys
from sympy import primerange
from common import *
x1, x2 = 300000, 400000; cls = 1
xc = (x1 * x2) ** 0.5
primes = np.array([p for p in primerange(x1, x2) if p % 4 == 1], dtype=np.int64); P = len(primes)
spf = spf_sieve(int(1.1 * xc) + 2)
ks = odd_squarefree(int(0.9 * xc), int(1.1 * xc), spf); pool = ks[ks % 4 == cls]
rng = np.random.default_rng(5); kk = rng.choice(pool, 1500, replace=False)
def chi(k, n): return int(jacobi_col(k, np.array([n % k], dtype=np.int64), spf)[0]) if n % k else 0
# check chi_k(m) = chi_k(2) chi_k(t) on arc 1/2, and chi_k(m') = chi_k(3) chi_k(t') on arc 1/3 (k coprime to 3)
bad2 = bad3 = 0; acc = {}; accX = {}; accXX = {}
for k in kk:
    k = int(k)
    cnt = np.bincount(primes % k, minlength=k).astype(np.float64); W = np.conj(np.fft.fft(cnt)); X = W.real
    for t in (-1, -3, -5):
        m = (k + t) // 2; assert (k + t) % 2 == 0
        if chi(k, m) != chi(k, 2) * chi(k, t % k): bad2 += 1
    if k % 3:
        for tp in range(-6, 7):
            if (k + tp) % 3: continue
            mp = (k + tp) // 3
            if chi(k, mp) != chi(k, 3) * chi(k, tp % k): bad3 += 1
            for t in (-1, -3, -9):
                m = (k + t) // 2
                key = (t, tp); val = chi(k, m) * chi(k, mp)
                acc.setdefault(key, []).append(val)
                accX.setdefault(key, []).append(X[m] * X[mp] * 4 / (k * P))
                accXX.setdefault(key, []).append(val * X[m] * X[mp] * 4 / (k * P))
print("violations arc 1/2:", bad2, " arc 1/3:", bad3)
for key in sorted(acc):
    a = np.array(acc[key]); b = np.array(accX[key]); c = np.array(accXX[key])
    print(f"t={key[0]:+d} t'={key[1]:+d} n={2*3*key[0]*key[1]:+d}: E[chi chi'] = {a.mean():+.3f} ± {a.std()/math.sqrt(len(a)):.3f} (n={len(a)}) | E[XX'] = {b.mean():+.5f} | E[chi chi' XX'] = {c.mean():+.5f} | E[chi]E[XX'] = {a.mean()*b.mean():+.5f}")
