"""Independent recomputation for Lemma EN inputs: plain Python, dict counting, explicit packing check."""
import math
from math import gcd, isqrt
from fractions import Fraction
from collections import Counter, defaultdict
def check(N):
    r = round(N ** (1 / 3)); sN = math.sqrt(N); Q0, Q1 = sN, 2 * sN
    small, large = [], []
    for a in range(1, isqrt(r) + 1):
        for b in range(a, r // a + 1):
            if gcd(a, b) != 1 or not (0.8 * a <= b <= 4.4 * a): continue
            k = a * b; x0 = isqrt(4 * k * N) + (isqrt(4 * k * N) ** 2 < 4 * k * N)
            # zone of x in [x0, top): q with a q + b N / q < top  -> roots of a q^2 - top q + b N
            def zone(top):
                disc = top * top - 4 * a * b * N
                return (top - math.sqrt(disc)) / (2 * a), (top + math.sqrt(disc)) / (2 * a)
            if 16 * k <= r:
                small.append(zone(x0 + sN / (4 * r * math.sqrt(k)) + 1))
            else:
                lo, hi = zone(x0 + 1)
                if hi >= Q0 and lo <= Q1:
                    large.append((lo, hi, k, a * N + b - x0))
    tau = max(Counter(t[2] for t in large).values())
    diff = defaultdict(int)
    for i in range(len(large)):
        for j in range(len(large)):
            if i != j and large[i][2] != large[j][2]:
                diff[large[i][3] - large[j][3]] += 1
    rp = max(diff.values())
    # own greedy: scan fine grid of points left to right
    pts = []; grid = 400000
    blocked_until = Q0
    for t in range(grid + 1):
        x = Q0 + (Q1 - Q0) * t / grid
        if x <= blocked_until: continue
        if any(lo <= x <= hi for lo, hi in small): continue
        cont = [hi for lo, hi, _, _ in large if lo <= x <= hi]
        if not cont: continue
        pts.append(x); blocked_until = max(cont)
    viol = sum(1 for lo, hi, _, _ in large if sum(lo <= x <= hi for x in pts) > 1)
    M = len(pts)
    bound = min(M / (2 * (1 + tau)), 1.5 * (M * M / rp) ** (1 / 3))
    print(f'N={N:.3e}: K={len(large)} tau={tau} r\'={rp} M={M} (zones with >1 point: {viol}) '
          f'bound {bound:.1f} sqrt(M) {math.sqrt(M):.1f}')
for N in (10 ** 9 + 7, 10 ** 10 + 39):
    check(N)
