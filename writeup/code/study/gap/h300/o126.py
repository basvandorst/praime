import math
from fractions import Fraction as F

print("=== O2: the passage range vs Corollary B's range ===")
for Y in (10**9, 10**10, 10**12):
    X = math.isqrt(Y)
    g_lo = F(Y, (2*X)**2); g_hi = F(Y, (X+1)**2)
    print("  Y=%.0e  x in (%d,%d]  gamma in [%.4f, %.4f]  spans [1/4,1)? %s"
          % (Y, X, 2*X, float(g_lo), float(g_hi), "YES" if g_lo<=F(1,4)+F(1,1000) and g_hi>0.99 else "NO"))

print("\n=== O1: Y/x^2 vs the exact step Y/(x(x+1)) ===")
def B2n(u):
    u = u - math.floor(u)
    return 6*u*u - 6*u + 1
for Y in (10**9, 10**10, 10**12):
    X = math.isqrt(Y)
    num = 0.0; den = 0.0; n = 0; prev = None
    la = 0.0; lb = 0.0
    for x in range(X+1, 2*X+1):
        a = (Y % x)/x - 0.5
        if prev is not None:
            num += prev*a; n += 1
            la += B2n(Y/(x-1)**2)              # beta = Y/x^2   (342's statement)
            lb += B2n(Y/((x-1)*x))             # exact increment
        den += a*a; prev = a
    r = (num/n)/(den/(2*X-X))
    print("  Y=%.0e  measured r(1)=%.6f   law[Y/x^2]=%.6f (gap %.2e)   law[exact]=%.6f (gap %.2e)"
          % (Y, r, la/n, abs(r-la/n), lb/n, abs(r-lb/n)))

print("\n=== O6: Proposition F1 at d=1,2,3 ===")
def test_F1(Y, x0, d, ell):
    # P_d(t) = sum_{i<=d} (-1)^i Y t^i / x0^{i+1}, exact rationals
    coef = [F((-1)**i * Y, x0**(i+1)) for i in range(d+1)]
    sP = 0; sQ = 0; Fcount = 0; maxerr = F(0)
    for t in range(ell):
        P = sum(coef[i]*F(t**i) for i in range(d+1))
        Q = F(Y, x0+t)
        e = P-Q
        if abs(e) > maxerr: maxerr = abs(e)
        fP = math.floor(P); fQ = math.floor(Q)
        sP += fP; sQ += fQ
        if fP != fQ: Fcount += 1
    return sP, sQ, Fcount, float(maxerr)

bad = 0; tot = 0
for Y in (10**8, 10**10, 10**12):
    A = math.isqrt(Y)
    for frac in (1.0, 0.8, 0.6):
        x0 = int(frac*A)
        for d in (1, 2, 3):
            ell = max(2, int((x0**(d+2)/Y)**(1.0/(d+1))))
            ell = min(ell, 4000)
            sP, sQ, Fc, me = test_F1(Y, x0, d, ell)
            pred = (-1)**d * Fc          # sum(floor P - floor Q) = (-1)^d |F|
            ok = (sP - sQ) == pred and me <= 1
            tot += 1
            if not ok: bad += 1; print("    FAIL Y=%.0e x0=%d d=%d ell=%d: sP-sQ=%d pred=%d maxerr=%.3f"
                                       % (Y, x0, d, ell, sP-sQ, pred, me))
print("  F1: %d failures of %d (Y,x0,d) settings, every t checked, exact rationals" % (bad, tot))
