# segmented version: python3 zf4.py x M tag Bt kfrom kto  -> saves seg_{tag}_{kfrom}.npz ; combine with combine.py
import sys, numpy as np, sympy, time
x = int(sys.argv[1]); M = float(sys.argv[2]); tag = sys.argv[3]; Bt = int(sys.argv[4]); kfrom = int(sys.argv[5]); kto = int(sys.argv[6])
rng = np.random.default_rng(12345)
primes = [p for p in sympy.primerange(x, 2*x) if p % 4 == 1]
N = len(primes)
tables = []
for p in primes:
    t = -np.ones(p, dtype=np.int8); t[0] = 0
    t[(np.arange(1, p, dtype=np.int64)**2) % p] = 1
    tables.append(t)
K = int(4*M); kto = min(kto, K)
sf = np.ones(kto+1, dtype=bool); sf[0] = False; sf[0::2] = False
for q in sympy.primerange(3, int(kto**0.5)+1):
    sf[q*q::q*q] = False
W = np.zeros((Bt+1, N), dtype=np.float32); W[0] = 1
for b in range(1, Bt+1):
    idx = rng.integers(0, N, N); np.add.at(W[b], idx, 1)
acc = np.zeros((Bt+1, 5)); pw = np.zeros(5)
chunk = 1 << 18
t0 = time.time()
parr = np.array(primes, dtype=np.int32)
for s in range(kfrom, kto+1, chunk):
    e = min(s+chunk, kto+1)
    k = np.arange(s, e, dtype=np.int32); m = sf[s:e]; k = k[m]
    if k.size == 0: continue
    kf = k.astype(np.float64)
    w = (kf/M)**4*np.exp(-(kf/M)**2/2)
    chi = np.empty((N, k.size), dtype=np.int8)
    for i, (p, t) in enumerate(zip(primes, tables)):
        chi[i] = t[k % p]
    chif = chi.astype(np.float32)
    S = (W @ chif).astype(np.float64)
    for j in range(5):
        acc[:, j] += (S**j) @ w
    S0 = S[0]
    c2 = (chif*chif); P2 = c2.sum(0).astype(np.float64); P3 = (c2*chif).sum(0).astype(np.float64); P4 = (c2*c2).sum(0).astype(np.float64)
    pw += [np.dot(w, S0**4), np.dot(w, S0**2*P2), np.dot(w, P2**2), np.dot(w, S0*P3), np.dot(w, P4)]
np.savez(f"seg_{tag}_{kfrom}.npz", acc=acc, pw=pw, W=W, N=N, M=M, x=x)
print(f"{tag} seg {kfrom}-{kto} N={N} time={time.time()-t0:.0f}s", flush=True)
