"""Referee 100: blind reimplementation of the 10m rule, prediction side only.

Rule (as read from KNOTS 10m): V(r) = delta * E_k[(S_ref(k)^2 - J)/J], with the
reference set the integers n = 1 mod 4 in the cell with spf(n) > 31 and n not a
perfect square, J its size, S_ref(k) = sum_n (n/k) (Jacobi), delta = P/J where P is
the number of primes p = 1 mod 4 in the cell.  No other number from the primes.

Cell [2400000, 2600000), x_c = 2.5e6.  Moduli: odd squarefree k, r = k/x_c in 31
bins of 1/6 octave over [0.25, 9], class c = k mod 4, up to 2500 moduli per bin and
class (seed 20261225), same moduli later used for measurement.
Writes moduli.npz (k, bin, class, S_ref) and pred.json.
"""
import numpy as np, gmpy2, json, time, sys
X1, X2 = 2400000, 2600000
XC = 2.5e6
Z = 31
NK = 2500
SEED = 20261225
t0 = time.time()

# --- sieve: spf > 31 and primality for the cell ---
N = X2 - X1
n = np.arange(X1, X2, dtype=np.int64)
is_sieved = np.ones(N, dtype=bool)          # spf(n) > 31 (for odd n: no factor 3..31)
is_prime = np.ones(N, dtype=bool)
import math
lim = int(math.isqrt(X2)) + 1
small = np.ones(lim + 1, dtype=bool); small[:2] = False
for i in range(2, int(math.isqrt(lim)) + 1):
    if small[i]:
        small[i*i::i] = False
primes_small = np.nonzero(small)[0]
for q in primes_small:
    start = (-X1) % q
    if q <= Z:
        is_sieved[start::q] = False
    sl = is_prime[start::q]
    sl[:] = False
    is_prime[start::q] = sl
    # a prime q itself in the cell is impossible (q <= sqrt(X2) < X1)
mod4 = (n % 4 == 1)
sq = np.zeros(N, dtype=bool)
for s in range(int(math.isqrt(X1)), int(math.isqrt(X2)) + 2):
    if X1 <= s*s < X2:
        sq[s*s - X1] = True
ref = n[mod4 & is_sieved & ~sq]
pr = n[mod4 & is_prime]
J, P = len(ref), len(pr)
delta = P / J
print("J =", J, "P =", P, "delta =", delta, "primes in ref:", int(np.isin(pr, ref).all()))

# --- moduli ---
rng = np.random.default_rng(SEED)
edges = 0.25 * 2.0 ** (np.arange(32) / 6.0)
def squarefree_odd(ks):
    out = []
    for k in ks:
        k = int(k)
        if k % 2 == 0: continue
        m = k; ok = True
        for q in primes_small[1:]:
            if q*q > m: break
            if m % q == 0:
                m //= q
                if m % q == 0: ok = False; break
        if ok: out.append(k)
    return out
ks, kb, kc = [], [], []
for b in range(31):
    lo, hi = int(edges[b] * XC), int(edges[b+1] * XC)
    for c in (1, 3):
        chosen = set()
        tries = 0
        while len(chosen) < NK and tries < 40:
            cand = rng.integers(lo, hi, size=3*NK)
            cand = cand[(cand % 4) == c]
            for k in squarefree_odd(cand):
                if lo <= k < hi: chosen.add(k)
                if len(chosen) >= NK: break
            tries += 1
        chosen = sorted(chosen)
        ks += chosen; kb += [b]*len(chosen); kc += [c]*len(chosen)
ks = np.array(ks, dtype=np.int64); kb = np.array(kb); kc = np.array(kc)
print("moduli:", len(ks), "time", round(time.time()-t0, 1))

# --- reference column sums ---
ref_list = ref.tolist()
Jc = gmpy2.jacobi
S = np.zeros(len(ks), dtype=np.int64)
for i, k in enumerate(ks.tolist()):
    kk = gmpy2.mpz(k)
    S[i] = sum(map(Jc, ref_list, [kk]*J))
    if i % 5000 == 0: print(i, round(time.time()-t0, 1), flush=True)
np.savez_compressed("moduli.npz", k=ks, bin=kb, cls=kc, S_ref=S, J=J, P=P)

# --- V_pred per bin and class, k-sampling error from 8 groups ---
stat = (S.astype(float)**2 - J) / J
pred = {"J": J, "P": P, "delta": delta, "edges": edges.tolist(), "bins": []}
for b in range(31):
    for c in (1, 3):
        m = (kb == b) & (kc == c)
        v = stat[m]
        V = delta * v.mean()
        g = np.array_split(v, 8)
        gm = np.array([delta * x.mean() for x in g])
        se_k = gm.std(ddof=1) / np.sqrt(8)
        err = max(2*se_k, 0.025 + 0.10*abs(V))
        pred["bins"].append({"bin": b, "cls": c, "r_lo": edges[b], "r_hi": edges[b+1],
                             "n_k": int(m.sum()), "V_pred": V, "se_k": se_k, "err": err})
json.dump(pred, open("pred.json", "w"), indent=1)
print("done", round(time.time()-t0, 1))
