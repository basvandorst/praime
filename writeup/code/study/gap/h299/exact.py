"""P1 + P8: exact Parseval variance, and the general-block constant g(c)."""
from fractions import Fraction as F
import math, random

def var_brute(beta, n, N=20000):
    """Var over c of S_n(c) = sum_{h<n} psi(c+h beta), by exact integration on a fine grid.
       psi piecewise linear -> use many sample points; we compare orders of magnitude only
       via the Fourier form, so use high-resolution Riemann sum."""
    tot = 0.0; tot2 = 0.0
    for i in range(N):
        c = (i + 0.5) / N
        s = 0.0
        for h in range(n):
            t = (c + h * beta) % 1.0
            s += t - 0.5
        tot += s; tot2 += s * s
    m = tot / N
    return tot2 / N - m * m

def var_parseval(beta, n, M=200000):
    """V = Var/sigma^2 = (6/pi^2) sum_m m^-2 sin^2(pi m n beta)/sin^2(pi m beta)."""
    s = 0.0
    for m in range(1, M + 1):
        sb = math.sin(math.pi * m * beta)
        if abs(sb) < 1e-14:
            term = float(n * n)
        else:
            term = (math.sin(math.pi * m * n * beta) / sb) ** 2
        s += term / (m * m)
    return (6.0 / math.pi ** 2) * s

def var_statform(beta, n):
    """V = n + 12 sum_{d=1}^{n-1} (n-d) B_2({d beta}) -- the stationary-process form."""
    s = float(n)
    for d in range(1, n):
        u = (d * beta) % 1.0
        s += 12.0 * (n - d) * (u * u - u + 1.0 / 6.0)
    return s

rng = random.Random(20261227)
print("P1: exact Parseval vs stationary form vs brute force (sigma^2 = 1/12)")
print(f"{'beta':>12} {'n':>5} {'Parseval':>12} {'statform':>12} {'relerr':>10} {'brute/s2':>11}")
worst = 0.0
for _ in range(6):
    beta = 0.25 + 0.75 * rng.random()
    for n in (1, 7, 50, 200):
        vp = var_parseval(beta, n)
        vs = var_statform(beta, n)
        rel = abs(vp - vs) / max(abs(vs), 1e-30)
        worst = max(worst, rel)
        vb = var_brute(beta, n, 4000) * 12.0 if n <= 50 else float('nan')
        print(f"{beta:12.8f} {n:5d} {vp:12.6f} {vs:12.6f} {rel:10.2e} {vb:11.6f}")
print(f"worst relative error Parseval vs statform: {worst:.3e}")

print()
print("P8: general-block constant g(c) = 1 - 4/c + 2/c^2 + 2/c^3")
def g(c): return 1 - 4.0/c + 2.0/c**2 + 2.0/c**3
# exact moments by Fraction where c rational
def g_exact(c):
    c = F(c)
    Eb = F(1, 1)/c
    Eb2 = (c*c + c + 1) / (3 * c**3)
    return 6*Eb2 - 6*Eb + 1
for c in (F(3,2), F(2), F(5,2), F(3), F(4), F(10)):
    print(f"  c = {str(c):>6}  g = {g_exact(c)}  = {float(g_exact(c)):+.6f}")
cstar = (1 + math.sqrt(7)) / 2
print(f"  c* = (1+sqrt7)/2 = {cstar:.7f}   g(c*) = {g(cstar):+.7f}")
# verify c* is the minimiser and scan for any c with g < -1/2
lo = min((g(1 + 0.0001*k), 1 + 0.0001*k) for k in range(1, 300000))
print(f"  scan c in (1, 31]: minimum g = {lo[0]:+.7f} at c = {lo[1]:.4f}")
print(f"  any c with g(c) < -0.5 ?  {'YES' if lo[0] < -0.5 else 'NO'}")
