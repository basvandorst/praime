import sys, itertools
from functools import lru_cache

def check(p, r, d):
    q = p**r
    N = q**d - 1
    cap = d * (p - 1)
    W = [p**w for w in range(r)]
    allt = [t for t in itertools.product(range(cap + 1), repeat=r) if any(t) and sum(a * b for a, b in zip(t, W)) % (q - 1) == 0]
    S = set(allt)
    def minimal(t):
        for s in itertools.product(*[range(x + 1) for x in t]):
            if any(s) and s != t and s in S:
                return False
        return True
    types = [t for t in allt if minimal(t)]
    @lru_cache(maxsize=None)
    def G(c):
        best = 0
        for t in types:
            if all(a <= b for a, b in zip(t, c)):
                best = max(best, 1 + G(tuple(b - a for a, b in zip(t, c))))
        return best
    def lsum(m):
        s = 0
        for _ in range(d):
            s += m % q
            m //= q
        return s
    bad = 0
    for k in range(1, N):
        c = [0] * r
        m = k
        for e in range(r * d):
            c[e % r] += m % p
            m //= p
        g = G(tuple(c))
        L = min(lsum(pow(p, i) * k % N) // (q - 1) for i in range(r))
        if g != L:
            bad += 1
    print(f"q={q} d={d} k-range={N-1} G_q!=L_BT: {bad} (minimal group types {len(types)})", flush=True)

for args in [(2,2,2),(2,2,3),(2,2,4),(2,2,5),(3,2,2),(3,2,3),(2,3,2),(2,3,3),(2,3,4),(5,2,2),(3,3,2),(2,4,2),(2,4,3)]:
    check(*args)
