"""h252 / idea 29: exact-integer verification of the mod-2 and mod-4 facts,
the 2^k tower, and the prime-times-square decomposition of A_1.
Exact integers only (numpy int64 counts, python ints for the identities)."""
import numpy as np, json, math

N = 2_000_000

# divisor counts by the symmetric sieve: cnt[n] = #{a <= sqrt n : a | n}
cnt = np.zeros(N + 1, dtype=np.int32)
for a in range(1, math.isqrt(N) + 1):
    cnt[a * a::a] += 1
issq = np.zeros(N + 1, dtype=np.int32)
issq[[s * s for s in range(1, math.isqrt(N) + 1)]] = 1
d = 2 * cnt - issq                       # d(n) = 2*#{a<=sqrt n: a|n} - [n square]

# independent check of d on a sample, by trial division
rng = np.random.default_rng(29)
samp = rng.integers(1, N + 1, 400)
bad_d = sum(1 for n in samp
            if int(d[n]) != sum(1 for a in range(1, int(n) + 1) if int(n) % a == 0))

D = np.cumsum(d.astype(np.int64))        # D[Y] = sum_{n<=Y} d(n)
res = {"bad_d_vs_trial_division": int(bad_d), "n_sampled": 400}

# ---- P1: D(Y) = floor(sqrt Y) mod 2
Ys = np.arange(1, N + 1)
sq = np.sqrt(Ys).astype(np.int64)
sq = np.where((sq + 1) ** 2 <= Ys, sq + 1, sq)           # exact isqrt
assert np.all(sq * sq <= Ys) and np.all((sq + 1) ** 2 > Ys)
res["P1_failures"] = int(np.count_nonzero((D[1:] - sq) % 2))

# ---- smallest prime factor, for exponent patterns
spf = np.zeros(N + 1, dtype=np.int32)
for p in range(2, math.isqrt(N) + 1):
    if spf[p] == 0:
        spf[p * p::p] = np.where(spf[p * p::p] == 0, p, spf[p * p::p])
for p in range(2, N + 1):
    if spf[p] == 0:
        spf[p] = p

def exps(n):
    e = {}
    while n > 1:
        p = int(spf[n]); c = 0
        while n % p == 0:
            n //= p; c += 1
        e[p] = c
    return e

# ---- P2: d_half(n) = cnt(n) odd  <=>  n = q^(4k+1) m^2 (q prime, q!|m)
#                                  or  n square with d(n) = 3 mod 4
def shape_P2(n):
    e = exps(n)
    odd = [c for c in e.values() if c % 2 == 1]
    if len(odd) == 0:                      # n is a square
        return int(d[n]) % 4 == 3
    return len(odd) == 1 and odd[0] % 4 == 1

res["P2_failures"] = sum(1 for n in range(1, N + 1)
                         if (int(cnt[n]) % 2 == 1) != shape_P2(n))

# ---- P3: the tower D(Y) = sum_j 2^j B_j(Y)
JMAX = int(d.max()).bit_length()
B = {j: np.cumsum(((d >> j) & 1).astype(np.int64)) for j in range(JMAX)}
checkpoints = [10**3, 10**4, 10**5, 10**6, N]
res["JMAX"] = JMAX
res["P3_failures"] = sum(1 for Y in checkpoints
                         if int(D[Y]) != sum((1 << j) * int(B[j][Y]) for j in range(JMAX)))

# ---- P6: #{n<=Y : d(n) = 2 mod 4} = sum_{k,m} #{q : q^(4k+1) m^2 <= Y, q!|m}
primes = [p for p in range(2, N + 1) if spf[p] == p]
def pts_count(Y):                                  # prime-times-square count
    tot = 0; k = 0
    while True:
        ex = 4 * k + 1
        if 2 ** ex > Y:
            break
        m = 1
        while True:
            lim = Y // (m * m)
            if lim < 2 ** ex:
                break
            for q in primes:
                if q ** ex > lim:
                    break
                if m % q != 0:
                    tot += 1
            m += 1
        k += 1
    return tot

res["P6"] = []
for Y in [10**4, 10**5, 10**6, N]:
    lhs = int(np.count_nonzero(d[1:Y + 1] % 4 == 2))
    res["P6"].append({"Y": Y, "lhs": lhs, "rhs": pts_count(Y), "ok": lhs == pts_count(Y)})
res["P6_failures"] = sum(1 for r in res["P6"] if not r["ok"])

# ---- the demand law: D mod 2^k = sum_{j<k} 2^j (B_j mod 2^{k-j})
dem = []
for k in range(1, 7):
    f = sum(1 for Y in checkpoints
            if int(D[Y]) % (1 << k) !=
               sum((1 << j) * (int(B[j][Y]) % (1 << (k - j))) for j in range(k)) % (1 << k))
    dem.append({"k": k, "failures": f})
res["demand_law"] = dem

# ---- densities at the small scales (main-run figures come from bits.py)
res["dens_2e6"] = {j: int(B[j][N]) / N for j in range(min(JMAX, 8))}
res["A1_parts_2e6"] = {
    "d=2 mod 4": int(np.count_nonzero(d[1:N + 1] % 4 == 2)) / N,
    "d=3 mod 4 (squares)": int(np.count_nonzero(d[1:N + 1] % 4 == 3)) / N,
}
print(json.dumps(res, indent=1))
json.dump(res, open("ident.json", "w"), indent=1)
