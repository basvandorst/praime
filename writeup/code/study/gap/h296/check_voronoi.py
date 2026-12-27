"""h293: independent numerical check of the twisted Voronoi formula AS TRANSCRIBED FROM
the primary source (Ernvall-Hytonen, arXiv:1409.6274, eq. (1) of Section 2, attributed
there to Jutila, Tata Lectures vol. 80, Theorem 1.7), and of the band's position relative
to that source's hypotheses.  Run: .venv/bin/python -I check_voronoi.py
"""
from mpmath import mp, mpf, exp, sqrt, pi, log, euler, bessely, besselk, quad, e, mpc
mp.dps = 30

def e_(z):           # e(z) = exp(2 pi i z)
    return exp(2j * pi * z)

def lhs(h, k, M, D, w):
    """sum_{M<=n<=M+D} d(n) w(n) e(n h/k), eta = 0 (pure rational twist)."""
    from sympy import divisor_count
    s = mpc(0)
    for n in range(int(M), int(M + D) + 1):
        s += int(divisor_count(n)) * w(n) * e_(mpf(h) * n / k)
    return s

def rhs(h, k, M, D, w, NMAX):
    hb = pow(h, -1, k) if k > 1 else 0
    main = quad(lambda x: (log(x) + 2 * euler - 2 * log(k)) * w(x), [M, M + D]) / k
    tot = mpc(main)
    from sympy import divisor_count
    for n in range(1, NMAX + 1):
        dn = int(divisor_count(n))
        iy = quad(lambda x: bessely(0, 4 * pi * sqrt(n * x) / k) * w(x), [M, M + D])
        ik = quad(lambda x: besselk(0, 4 * pi * sqrt(n * x) / k) * w(x), [M, M + D])
        tot += dn * (-2 * pi * e_(-mpf(n) * hb / k) * iy + 4 * e_(mpf(n) * hb / k) * ik) / k
    return tot

if __name__ == "__main__":
    # smooth bump supported in [M, M+D], as the source requires (support in [M,M+D])
    def mk(M, D):
        c, r = M + D / 2, D / 2
        def w(x):
            u = (mpf(x) - c) / r
            if abs(u) >= 1:
                return mpf(0)
            return exp(-1 / (1 - u * u)) * e  # normalised so w(c)=1
        return w
    print("twisted Voronoi, source eq. (1) with eta = 0, exact-integer LHS vs dual RHS")
    for (h, k, M, D, NMAX) in [(1, 1, 400, 200, 60), (2, 5, 400, 200, 60),
                               (3, 7, 900, 300, 90), (5, 12, 1200, 400, 200)]:
        w = mk(M, D)
        L = lhs(h, k, M, D, w)
        R = rhs(h, k, M, D, w, NMAX)
        hb = pow(h, -1, k) if k > 1 else 0
        print(f"  a/q = {h}/{k}  abar = {hb}  LHS = {complex(L):.8f}")
        print(f"                       RHS = {complex(R):.8f}   rel.err = {float(abs(L-R)/abs(L)):.3e}")
    print()
    print("Jutila / Ernvall-Hytonen Theorem 2 hypothesis |eta| <= M^(-1/4) k^(-1)")
    print("with M = Y, eta ~ 1/H, H = 1.31 Y^(1/3): admissible k <= Y^(1/12)/1.31.")
    for Y, kbar in [(10**8, 15.59), (10**9, 21.92), (10**10, 31.77)]:
        kmax = mpf(Y) ** (mpf(1) / 12) / mpf('1.31')
        print(f"  Y = 1e{len(str(Y))-1}: measured mean cell k = {kbar}, admissible k <= {float(kmax):.3f},"
              f" over by {float(kbar/kmax):.2f}")
    print("  Theorem 1 (unconditional) error O(M^(1/2) log M) = sqrt(Y) log Y;"
          " band count is Y^(1/3):")
    for Y in [10**8, 10**10, 10**12]:
        print(f"    Y = 1e{len(str(Y))-1}: sqrt(Y)logY / Y^(1/3) = "
              f"{float(sqrt(mpf(Y))*log(Y)/mpf(Y)**(mpf(1)/3)):.4g}")
