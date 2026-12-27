"""h274: Delta - structure identities, exact linear (Euclidean) solver, breakage cost.
Exact integers only; no floats in any count, floor or divisibility test."""

def icbrt_round(n, d):
    """nearest integer to (n/d)**(1/3), exact integers."""
    lo, hi = 0, 1
    while hi**3 * d < n: hi *= 2
    while lo + 1 < hi:
        mid = (lo + hi)//2
        if mid**3 * d <= n: lo = mid
        else: hi = mid
    return lo if (2*lo+1)**3 * d >= 8*n else lo+1

def piece(Y, x0):
    return icbrt_round(x0**4, Y), x0**3

def resid(Y, x0, D, l):
    return [ (Y*(x0*x0 - x0*t + t*t)) % D for t in range(l) ]

def windows(D, M):
    """S_- = {r in [0,W]} (W+1 residues), S_+ = {r in [D-W, D-1]} (W residues)."""
    W = (D - 1)//M
    return W

def delta_brute(r, D, M):
    W = windows(D, M)
    sm = sum(1 for v in r if v <= W)
    sp = sum(1 for v in r if v >= D - W)
    nint = sum(1 for v in r if v == 0)
    return sp - sm, sm, sp, nint, W

# ---------------- exact linear solver: Euclidean descent ----------------
STEPS = [0]
def floor_sum(n, m, a, b):
    """sum_{i<n} floor((a*i+b)/m) exactly, by Euclidean descent."""
    assert m > 0 and n >= 0 and a >= 0 and b >= 0
    ans = 0
    while True:
        STEPS[0] += 1
        if a >= m:
            ans += (n-1)*n//2 * (a//m); a %= m
        if b >= m:
            ans += n * (b//m); b %= m
        y = a*n + b
        if y < m: return ans
        n, b, m, a = y//m, y % m, a, m

def count_lt(n, m, a, b, w):
    """#{i<n : (a*i+b) mod m < w} exactly, O(log m)."""
    if w <= 0: return 0
    if w >= m: return n
    return floor_sum(n, m, a, b) - floor_sum(n, m, a, (b - w) % m if b >= w else (b - w) + m*((w-b+m-1)//m))

def count_lt_safe(n, m, a, b, w):
    """as count_lt but shifting b upward by a multiple of m so b-w >= 0."""
    if w <= 0: return 0
    if w >= m: return n
    k = 0
    while b + k*m < w: k += 1
    b2 = b + k*m
    return floor_sum(n, m, a, b2) - floor_sum(n, m, a, b2 - w) - 0

def delta_linear(n, D, a, b, M):
    """signed two-sided count for the LINEAR residue (a*i+b) mod D, tolerance 1/M."""
    W = windows(D, M)
    sm = count_lt_safe(n, D, a, b, W + 1)
    sp = n - count_lt_safe(n, D, a, b, D - W)
    return sp - sm, sm, sp

def linear_resid(Y, x0, D, l):
    """the piece's residue with the quadratic term dropped: (-Y x0 t + Y x0^2) mod D."""
    a = (-Y*x0) % D
    b = (Y*x0*x0) % D
    return a, b, [ (a*t + b) % D for t in range(l) ]
