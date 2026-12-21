"""G(Z) = #{(a, b, r): a < b, a b r^2 <= Z} by the 5/12 decomposition, with operation counts.
Validation against the direct sum_r D_half(Z // r^2)."""
import sys, time
from math import isqrt
from hull import hull_count, hyperbola, inv_square, sqrt_curve, Stat

def icbrt(n):
    r = int(round(n ** (1 / 3)))
    while r ** 3 > n: r -= 1
    while (r + 1) ** 3 <= n: r += 1
    return r

def iroot4(n):
    r = int(round(n ** 0.25))
    while r ** 4 > n: r -= 1
    while (r + 1) ** 4 <= n: r += 1
    return r

C1 = 2   # direct columns below C1 * (2Y)^(1/3)

def S_hyp(Y, s):
    """sum_{x=1}^{s} Y // x with s <= sqrt(Y)."""
    xmin = min(s + 1, C1 * icbrt(2 * Y) + 1)
    tot = 0
    for x in range(1, xmin):
        tot += Y // x
    Stat.ops += xmin
    if xmin <= s:
        fl, ins, st = hyperbola(Y)
        tot += hull_count(xmin, s, fl, ins, st)
    return tot

def D(Y):
    if Y <= 0: return 0
    s = isqrt(Y)
    return 2 * S_hyp(Y, s) - s * s

def D_direct(Y):
    if Y <= 0: return 0
    s = isqrt(Y)
    return 2 * sum(Y // x for x in range(1, s + 1)) - s * s

def T(Y, r1, r2):
    """sum_{r=r1}^{r2} Y // r^2 (r2 <= sqrt Y)."""
    if r2 < r1: return 0
    rs = icbrt(2 * Y)                # unit slope
    tot = 0
    r_end_steep = min(r2, rs)
    if r_end_steep >= r1:
        fl, ins, st = inv_square(Y)
        tot += hull_count(r1, r_end_steep, fl, ins, st)
    r0 = max(r1 - 1, rs)
    if r2 > r0:
        # flat part: r in (r0, r2], counted by rows b
        bc = Y // (r2 * r2)          # rows b with isqrt(Y//b) >= r2
        B = Y // ((r0 + 1) ** 2)     # rows with isqrt(Y//b) >= r0 + 1
        tot += bc * (r2 - r0)
        if B > bc:
            fl, ins, st = sqrt_curve(Y)
            tot += hull_count(bc + 1, B, fl, ins, st) - (B - bc) * r0
    return tot

def G(Z):
    N = isqrt(Z)
    R = iroot4(Z)
    part1 = 0
    for r in range(1, R + 1):
        part1 += D(Z // (r * r))
    part2 = 0
    a = 1
    while True:
        rmax = N // a
        if rmax <= R: break
        Y = Z // a
        part2 += T(Y, R + 1, rmax) - a * (rmax - R)
        a += 1
    DN = D(N)
    part3 = DN - sum(N // r for r in range(1, R + 1))
    Stat.ops += R
    H = part1 + 2 * part2 + part3
    return (H - DN) // 2, H, a - 1

def G_direct(Z):
    tot = 0
    for r in range(1, isqrt(Z) + 1):
        Y = Z // (r * r)
        tot += (D_direct(Y) - isqrt(Y)) // 2
    return tot

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "check":
        import random
        rng = random.Random(5)
        bad = 0
        for Z in [10, 100, 1000, 12345, 10 ** 5, 999999, 10 ** 6 + 7, 5 * 10 ** 6, 10 ** 7, 3 * 10 ** 7] + [rng.randint(10, 10 ** 7) for _ in range(30)]:
            g, H, na = G(Z)
            gd = G_direct(Z)
            if g != gd:
                bad += 1; print("FAIL", Z, g, gd)
        print("small checks: failures", bad)
        for Z in [10 ** 8, 10 ** 9, 10 ** 10]:
            t = time.time(); Stat.ops = 0
            g, H, na = G(Z)
            t1 = time.time() - t; ops = Stat.ops
            t = time.time(); gd = G_direct(Z); t2 = time.time() - t
            print(f"Z=10^{len(str(Z))-1}: G={g} direct={gd} equal={g==gd}  ops={ops} ops/Z^(5/12)={ops/Z**(5/12):.2f} ops/sqrtZ={ops/Z**0.5:.3f} time hull {t1:.1f}s direct {t2:.1f}s a_max={na}")
    else:
        for e in range(8, int(sys.argv[2]) + 1):
            Z = 10 ** e
            t = time.time(); Stat.ops = 0
            g, H, na = G(Z)
            print(f"Z=10^{e}: G={g} ops={Stat.ops} ops/Z^(5/12)={Stat.ops/Z**(5/12):.2f} ops/sqrtZ={Stat.ops/Z**0.5:.3f} time {time.time()-t:.1f}s", flush=True)
