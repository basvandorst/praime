import math, random
from math import gcd, isqrt
from fractions import Fraction
rng = random.Random(5)
N = 58557740025342264479            # 20-digit N from run1 (factors not used)
sq = math.sqrt(N)
r = round(0.25 * N ** 0.2); m = round(2 * N ** 0.2)
x0 = lambda a, b: math.sqrt(4 * a * b * N)
w = lambda a, b: sq / (4 * r * math.sqrt(a * b))
print(f'N = {N}, r = {r}, m = {m}')

# T1: mediant corrections
rows = []
def farey_neighbours(R):
    out = []
    for a in range(1, R + 1):
        for b in range(1, R // a + 1):
            if gcd(a, b) != 1: continue
            # right neighbour (a',b') with a b' - a' b = 1, small
            for a2 in range(1, R + 1):
                if (1 + a2 * b) % a == 0:
                    b2 = (1 + a2 * b) // a
                    if a2 * b2 <= R: out.append((a, b, a2, b2))
                    break
    return out
worst_ratio_err, below = 0, 0
pairs = farey_neighbours(r)
for a, b, a2, b2 in pairs:
    A, B = a + a2, b + b2
    corr = x0(A, B) - x0(a, b) - x0(a2, b2)
    pred = sq / (4 * a * b2 * math.sqrt(A * B))
    worst_ratio_err = max(worst_ratio_err, abs(corr / pred - 1))
    below += corr < w(A, B)
print(f'T1: {len(pairs)} neighbour pairs; max |corr/pred - 1| = {worst_ratio_err:.3f}; '
      f'pairs with correction < window: {below}')
big = [(a, b, a2, b2) for a, b, a2, b2 in pairs if a * b2 > 50]
errs = [abs((x0(a+a2, b+b2) - x0(a, b) - x0(a2, b2)) / (sq / (4*a*b2*math.sqrt((a+a2)*(b+b2)))) - 1) for a, b, a2, b2 in big]
print(f'    restricted to a*b2 > 50: {len(big)} pairs, max rel err {max(errs):.4f}')

# coverage interval in q (real) of pair (a,b) with window K: aq + bN/q <= f + K
def cov(a, b, K):
    f = x0(a, b); c = f + K
    disc = c * c - 4 * a * b * N
    lo = (c - math.sqrt(disc)) / (2 * a); hi = (c + math.sqrt(disc)) / (2 * a)
    return lo, hi
def union_len(iv):
    iv = sorted(iv); tot = 0; cur_lo, cur_hi = iv[0]
    for lo, hi in iv[1:]:
        if lo > cur_hi: tot += cur_hi - cur_lo; cur_lo, cur_hi = lo, hi
        else: cur_hi = max(cur_hi, hi)
    return tot + cur_hi - cur_lo

# T2: flat strips around rays rho0, pairs with f - L <= K, a <= Amax
K = m
print('T2: flat strip (f affine within K = m) around ray rho0')
for rho0 in (1.37, 2.9, 7.3):
    for Amax in (200, 2000, 20000):
        iv = []
        for a in range(1, Amax + 1):
            bc = a * rho0
            d = 2 * rho0 ** 0.75 * math.sqrt(K * a) / sq ** 0.5
            for b in range(max(1, math.ceil(bc - d)), math.floor(bc + d) + 1):
                if gcd(a, b) != 1: continue
                L = (a * math.sqrt(rho0) + b / math.sqrt(rho0)) * sq
                if L - x0(a, b) <= K:
                    iv.append(cov(a, b, K))
        if not iv: continue
        u = union_len(iv); s = sum(h - l for l, h in iv); best = max(h - l for l, h in iv)
        print(f'   rho0={rho0:<5} a<={Amax:<6} pairs {len(iv):5d}  union/best {u/best:6.2f}  sum/union {s/u:8.2f}')

# T3: Harvey's pair set with lemma windows
iv = [cov(a, b, w(a, b)) for a in range(1, r + 1) for b in range(1, r // a + 1) if gcd(a, b) == 1]
u = union_len(iv); s = sum(h - l for l, h in iv)
print(f'T3: Harvey pairs {len(iv)}: sum/union of q-coverage {s/u:.2f}; union covers q in '
      f'[{min(l for l,h in iv)/sq:.3f}, {max(h for l,h in iv)/sq:.1f}] sqrt(N), needed up to sqrt(r) = {math.sqrt(r):.1f}')
