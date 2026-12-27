"""h293: falsifier for the transcription of the source's eq. (1): swap the two
inverse-residue phases (put e(+n abar/q) on Y_0 and e(-n abar/q) on K_0) and show the
identity breaks.  Same truncation as check_voronoi.py, so the comparison is fair."""
from mpmath import mp, mpf, exp, sqrt, pi, log, euler, bessely, besselk, quad, e, mpc
from sympy import divisor_count
mp.dps = 25

def e_(z): return exp(2j * pi * z)

def mk(M, D):
    c, r = M + D / 2, D / 2
    def w(x):
        u = (mpf(x) - c) / r
        return mpf(0) if abs(u) >= 1 else exp(-1 / (1 - u * u)) * e
    return w

def run(h, k, M, D, NMAX, swap):
    w = mk(M, D)
    hb = pow(h, -1, k) if k > 1 else 0
    L = sum(int(divisor_count(n)) * w(n) * e_(mpf(h) * n / k)
            for n in range(int(M), int(M + D) + 1))
    sy, sk = (1, -1) if swap else (-1, 1)
    R = mpc(quad(lambda x: (log(x) + 2 * euler - 2 * log(k)) * w(x), [M, M + D]) / k)
    for n in range(1, NMAX + 1):
        dn = int(divisor_count(n))
        iy = quad(lambda x: bessely(0, 4 * pi * sqrt(n * x) / k) * w(x), [M, M + D])
        ik = quad(lambda x: besselk(0, 4 * pi * sqrt(n * x) / k) * w(x), [M, M + D])
        R += dn * (-2 * pi * e_(sy * mpf(n) * hb / k) * iy
                   + 4 * e_(sk * mpf(n) * hb / k) * ik) / k
    return float(abs(L - R) / abs(L))

for (h, k, M, D, NMAX) in [(2, 5, 400, 200, 60), (3, 7, 900, 300, 90)]:
    a = run(h, k, M, D, NMAX, False)
    b = run(h, k, M, D, NMAX, True)
    print(f"a/q = {h}/{k}: as transcribed {a:.3e}   phases swapped {b:.3e}   ratio {b/a:.1f}")
