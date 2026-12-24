# Q-smooth-shift model: the part of each column carried by primes p whose shift |p - k| is Q-smooth. argv: x1 x2 tag
import numpy as np, math, sys, time
from sympy import primerange
x1, x2, tag = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
xc = (x1 * x2) ** 0.5
primes = np.array([p for p in primerange(x1, x2) if p % 4 == 1], dtype=np.int64); N = len(primes)
c8 = primes % 8 == 1
kmax = int(1.1 * xc) + 1
sq = np.ones(kmax + 1, dtype=bool)
for q in range(2, int(kmax ** 0.5) + 1): sq[q * q::q * q] = False
ks = np.arange(int(0.9 * xc), kmax + 1, dtype=np.int64); ks = ks[(ks % 2 == 1) & sq[ks]]; K = len(ks)
L = np.zeros((N, K), dtype=np.int8)
for i, p in enumerate(primes):
    p = int(p); tab = np.full(p, -1, dtype=np.int8); tab[(np.arange(1, p, dtype=np.int64) ** 2) % p] = 1; tab[0] = 0
    L[i] = tab[ks % p]
nmax = x2 - int(ks.min()) + 1
lpf = np.zeros(nmax + 1, dtype=np.int32)            # largest prime factor
for q in primerange(2, nmax + 1): lpf[q::q] = q
lpf[0] = 10 ** 9; lpf[1] = 1
Qs = [1, 2, 3, 5, 7, 11, 13, 17, 23, 31, 47, 71, 101, 151, 223, 331, 499, 751, 1009, 2003, 5003, 10007, 20011, 50021]
m1 = ks % 4 == 1; m3 = ~m1
def R4(S, P):
    V = ((S ** 2 - P) / P); D4 = S ** 4 - (6 * P - 8) * S ** 2 + 3 * P ** 2 - 6 * P
    return (D4 / P ** 2).mean() - 3 * V.mean() ** 2
def jack(fn, *arrs, nb=20):
    full = fn(*arrs); idx = np.arange(len(arrs[0])) % nb
    vals = np.array([fn(*[a[idx != b] for a in arrs]) for b in range(nb)])
    return full, math.sqrt((nb - 1) / nb * ((vals - vals.mean()) ** 2).sum())
S = L.sum(axis=0).astype(float); P = np.full(K, float(N)); P -= (L == 0).sum(axis=0)
S1 = L[c8].sum(axis=0).astype(float); P1 = np.full(K, float(c8.sum())) - (L[c8] == 0).sum(axis=0)
print("exact: V_1 %.4f V_3 %.4f ; R4(p=1 mod 8, k=1 mod 4) %.3f" % (((S ** 2 - P) / P)[m1].mean(), ((S ** 2 - P) / P)[m3].mean(), R4(S1[m1], P1[m1])))
print("Q | smooth frac | V_1^sm own | cross_1 | V_1 - own - cross (= complement own) | V_3^sm own | R4^sm (p=1 mod 8, k=1 mod 4) | R4 of complement")
for Q in Qs:
    Ssm = np.zeros(K); nsm = np.zeros(K); S1sm = np.zeros(K); n1sm = np.zeros(K)
    for i, p in enumerate(primes):
        msk = lpf[np.abs(int(p) - ks)] <= Q
        Ssm += L[i] * msk; nsm += msk
        if c8[i]: S1sm += L[i] * msk; n1sm += msk
    own1 = ((Ssm ** 2 - nsm) / P)[m1].mean(); own3 = ((Ssm ** 2 - nsm) / P)[m3].mean()
    cross1 = (2 * Ssm * (S - Ssm) / P)[m1].mean(); V1 = ((S ** 2 - P) / P)[m1].mean()
    r4sm = R4(S1sm[m1], np.maximum(n1sm[m1], 4)); r4c = R4((S1 - S1sm)[m1], P1[m1] - n1sm[m1])
    print("%6d | %.4f | %+.4f | %+.4f | %+.4f | %+.4f | %+.3f | %+.3f" % (Q, nsm.mean() / N, own1, cross1, V1 - own1 - cross1, own3, r4sm, r4c), flush=True)
# heavy tail: correlation of S^(1) with the smooth-shift sum for k = 1 mod 8
m18 = ks % 8 == 1
for Q in (13, 47, 223):
    S1sm = np.zeros(K)
    for i, p in enumerate(primes):
        if c8[i]: S1sm += L[i] * (lpf[np.abs(int(p) - ks)] <= Q)
    c = np.corrcoef(S1[m18], S1sm[m18])[0, 1]; top = np.argsort(-np.abs(S1))[:20]
    print("Q=%d: corr(S^(1), S^(1)_smooth) over k = 1 mod 8: %.3f ; top-20 columns: mean S^(1) %.1f, mean smooth part %.1f" % (Q, c, S1[top].mean(), S1sm[top].mean()))
# residue pattern of the top columns: (k/q) for q = 3..13
for t in np.argsort(-np.abs(S1))[:6]:
    k = int(ks[t]); print("k", k, "S1", int(S1[t]), [(q, pow(k % q, (q - 1) // 2, q)) for q in (3, 5, 7, 11, 13, 17, 19)])
