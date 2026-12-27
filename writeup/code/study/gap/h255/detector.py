"""Idea 28: the mod-m detector's forced coordinates. Exact integers only."""
from sympy import binomial, factorint, primefactors

def g_pp(m, a):
    """g_m(p^a) where m^omega = d_m * g_m, from d_m^{-1} = (1-x)^m."""
    c = [(-1)**j * int(binomial(m, j)) for j in range(m + 1)]
    return sum(c[j] * (m if a - j >= 1 else 1) for j in range(0, min(a, m) + 1))

def support(m, amax=None):
    return {a: g_pp(m, a) for a in range(1, (amax or m + 3) + 1) if g_pp(m, a)}

def check_identity(m, N):
    """Verify m^omega = d_m * g_m pointwise on [1,N]."""
    dm = [0] * (N + 1); dm[0] = 0
    prev = [1] * (N + 1); prev[0] = 0          # d_1
    for _ in range(m - 1):
        cur = [0] * (N + 1)
        for a in range(1, N + 1):
            for b in range(a, N + 1, a):
                cur[b] += prev[a]
        prev = cur
    dm = prev
    def g(n):
        r = 1
        for p, a in factorint(n).items():
            r *= g_pp(m, a)
        return r
    bad = 0
    for n in range(1, N + 1):
        s = sum(dm[d] * g(n // d) for d in range(1, n + 1) if n % d == 0 and g(n // d))
        if s != m ** len(primefactors(n)):
            bad += 1
    return bad

if __name__ == "__main__":
    for m in range(2, 9):
        s = support(m)
        print("m=%d  nonzero g_m(p^a) at a=%s  -> %d forced power coordinates (m-1=%d)"
              % (m, list(s.keys()), len(s), m - 1))
    for m in (2, 3):
        print("m=%d: identity failures on [1,20000]: %d" % (m, check_identity(m, 20000)))
