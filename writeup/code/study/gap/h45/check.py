"""gapH45: sector version of Hooley's equidistribution (Hypothesis S of h41/PROOF.md).

Part A. Reciprocity identity: for coprime a, b >= 1, n = a^2 + b^2, nu = a * b^{-1} mod n,
        nu/n == a/(b n) - abar/b (mod 1), abar = a^{-1} mod b.  Exact rational check.
Part B. Discrepancy of s_v = {N_v/n} over primitive v in an annular sector, and Weyl sums
        W_h versus the bound h^{1/2} T^{3/2} (log T)^2.
"""
import sys, math, time
from fractions import Fraction
import numpy as np

out = open(sys.argv[1] if len(sys.argv) > 1 else "/dev/stdout", "w")
def P(*a):
    print(*a); print(*a, file=out); out.flush()

# ---------- Part A: exact reciprocity ----------
t0 = time.time()
tested = fails = 0
for b in range(1, 301):
    for a in range(1, 301):
        if math.gcd(a, b) != 1:
            continue
        n = a * a + b * b
        nu = (a * pow(b, -1, n)) % n
        assert (nu * nu + 1) % n == 0
        abar = pow(a, -1, b) % b if b > 1 else 0
        lhs = Fraction(nu, n)
        rhs = Fraction(a, b * n) - Fraction(abar, b)
        d = lhs - rhs
        tested += 1
        if d.denominator != 1:
            fails += 1
P(f"A. reciprocity nu/n == a/(bn) - abar/b (mod 1): tested {tested} coprime pairs a,b <= 300, failures {fails}, {time.time()-t0:.1f}s")

# symmetry check: swapping (a,b), or negating a or b, sends nu to -nu (s -> 1-s)
sym_fail = 0
for b in range(1, 60):
    for a in range(1, 60):
        if math.gcd(a, b) != 1: continue
        n = a*a + b*b
        nu = (a * pow(b, -1, n)) % n
        nu_swap = (b * pow(a, -1, n)) % n
        nu_nega = ((-a) * pow(b, -1, n)) % n
        nu_negb = (a * pow(-b, -1, n)) % n
        if nu_swap != (-nu) % n or nu_nega != (-nu) % n or nu_negb != (-nu) % n:
            sym_fail += 1
P(f"A'. dihedral symmetries send nu -> -nu: failures {sym_fail} (a,b < 60)")

# ---------- Part B: sector discrepancy and Weyl sums ----------
def sector_shifts(T1, T2, th1, th2):
    """primitive (a,b), a,b>=1, T1 <= sqrt(a^2+b^2) < T2, atan2(a,b) in [th1, th2).
    Returns s = {a * b^{-1} mod n / n} computed directly (not via reciprocity)."""
    svals = []
    bmax = int(T2) + 1
    for b in range(1, bmax):
        lo = max(1, math.ceil(b * math.tan(th1)), math.ceil(math.sqrt(max(T1*T1 - b*b, 0))))
        hi = min(int(b * math.tan(th2)), int(math.sqrt(max(T2*T2 - b*b, 0))))
        # careful boundaries
        for a in range(lo, hi + 1):
            n = a*a + b*b
            if not (T1*T1 <= n < T2*T2): continue
            th = math.atan2(a, b)
            if not (th1 <= th < th2): continue
            if math.gcd(a, b) != 1: continue
            nu = (a * pow(b, -1, n)) % n
            svals.append(nu / n)
    return np.array(svals)

def discrepancy(s):
    s = np.sort(s); M = len(s)
    i = np.arange(1, M + 1)
    return max(np.max(i / M - s), np.max(s - (i - 1) / M))

def weyl(s, H):
    return [abs(np.exp(2j*np.pi*h*s).sum()) for h in range(1, H+1)]

T1, T2 = 2000.0, 4000.0
for (th1, th2, name) in [(0.2, 0.5, "width 0.3"), (0.6, 0.63, "width 0.03"), (0.0, math.pi/2, "quadrant (control)")]:
    t0 = time.time()
    s = sector_shifts(T1, T2, th1, th2)
    M = len(s)
    expect = 6/math.pi**2 * 0.5*(T2**2 - T1**2) * (th2 - th1)
    D = discrepancy(s)
    W = weyl(s, 8)
    bound = [math.sqrt(h) * T2**1.5 * math.log(T2)**2 for h in range(1, 9)]
    P(f"B. sector [{th1:.2f},{th2:.2f}) ({name}), t in [{T1:.0f},{T2:.0f}): M = {M} (expected {expect:.0f}), "
      f"discrepancy D = {D:.5f}, 1/sqrt(M) = {1/math.sqrt(M):.5f}, time {time.time()-t0:.1f}s")
    P("   |W_h|/M for h=1..8: " + " ".join(f"{w/M:.4f}" for w in W))
    P("   |W_h| vs Weil-bound h^(1/2) T^(3/2) log^2 T (ratio): " + " ".join(f"{w/b:.1e}" for w, b in zip(W, bound)))
    # histogram in 10 bins
    hist, _ = np.histogram(s, bins=10, range=(0, 1))
    P("   10-bin histogram / (M/10): " + " ".join(f"{h/(M/10):.3f}" for h in hist))

# growth test: D vs T for the width-0.3 sector, thin annulus t in [T, 1.1 T]
P("C. thin annulus t in [T, 1.1T], sector [0.2,0.5): D and M")
for T in [500, 1000, 2000, 4000, 8000]:
    s = sector_shifts(T, 1.1*T, 0.2, 0.5)
    P(f"   T = {T}: M = {len(s)}, D = {discrepancy(s):.5f}, D*sqrt(M) = {discrepancy(s)*math.sqrt(len(s)):.2f}")
out.close()
