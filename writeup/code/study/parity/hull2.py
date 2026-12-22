"""hull2.py: the hull walk of hull.py with BOTH sides of the Stern-Brocot refinement accelerated.
Same interface and the same lattice count as hull.hull_count; the stack holds runs (base, step, K)
standing for the directions base + k*step, k = 1..K.  Every run is found by exponential + binary
search, so a vertex costs O(log Z) tests (PROOF_AMORT.md); hull.py pushes the feasible side one
mediant at a time, which is what PROOF_512.md had to assume away.
Correctness rests on one fact: the region above a convex decreasing curve is convex, so along any
line the feasible points form an interval; each run below is a prefix in k of such a line.
"""
from math import isqrt

class Stat:
    ops = 0          # feasibility / steepness tests

def hull_count(x_lo, x_hi, fl, inside, steeper):
    if x_hi < x_lo:
        return 0
    x = x_hi
    y = fl(x) + 1
    total = 0

    def feas(d):               # P + d outside the curve
        Stat.ops += 1
        return not inside(x - d[0], y + d[1])

    lo = (1, 0)
    stack = [((0, 0), (0, 1), 1)]            # root: the single direction (0, 1)
    elem = lambda run, k: (run[0][0] + k * run[1][0], run[0][1] + k * run[1][1])
    while x > x_lo:
        if feas((1, 0)):
            total += y - 1
            x -= 1
            continue
        # ---- pop phase: cut the stack back to the deepest feasible direction
        while True:
            base, step, K = stack[-1]
            if feas(elem(stack[-1], K)):
                break
            # largest k in [1, K-1] with elem k feasible (prefix property); k = 0 means none
            a, b = 0, K                      # feas(a) unknown-or-true semantics: a = 0 stands for "none"
            while b - a > 1:
                mid = (a + b) // 2
                if feas(elem(stack[-1], mid)):
                    a = mid
                else:
                    b = mid
            if a == 0:
                lo = elem(stack[-1], 1)
                stack.pop()
                if not stack:
                    raise RuntimeError("root popped")
                continue
            lo = elem(stack[-1], a + 1)
            stack[-1] = (base, step, a)
            break
        # ---- refine phase
        while True:
            hi = elem(stack[-1], stack[-1][2])
            m = (lo[0] + hi[0], lo[1] + hi[1])
            if x - m[0] < x_lo:
                break
            if feas(m):
                # feasible run: hi + k*lo feasible for k = 1..K (prefix); bounded by the range
                kmax = (x - x_lo - hi[0]) // lo[0]
                def okf(k):
                    return k <= kmax and feas((hi[0] + k * lo[0], hi[1] + k * lo[1]))
                k = 1
                while okf(2 * k):
                    k *= 2
                a, b = k, 2 * k
                while b - a > 1:
                    mid = (a + b) // 2
                    if okf(mid):
                        a = mid
                    else:
                        b = mid
                stack.append((hi, lo, a))
            else:
                Stat.ops += 1
                if steeper(x - m[0], m[0], m[1]):
                    break
                def ok(k):
                    d = (lo[0] + k * hi[0], lo[1] + k * hi[1])
                    if x - d[0] < x_lo:
                        return False
                    Stat.ops += 2
                    return inside(x - d[0], y + d[1]) and not steeper(x - d[0], d[0], d[1])
                k = 1
                while ok(2 * k):
                    k *= 2
                a, b = k, 2 * k
                while b - a > 1:
                    mid = (a + b) // 2
                    if ok(mid):
                        a = mid
                    else:
                        b = mid
                lo = (lo[0] + a * hi[0], lo[1] + a * hi[1])
        hi = elem(stack[-1], stack[-1][2])
        if hi[0] == 0 or x - hi[0] < x_lo:
            break
        dx, dy = hi
        total += dx * (y - 1) + (dx - 1) * (dy + 1) // 2
        x -= dx
        y += dy
    for c in range(x_lo, x + 1):
        total += fl(c)
    return total

from hull import hyperbola, inv_square, sqrt_curve

if __name__ == "__main__":
    import random, sys, time
    import hull
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
    bad = 0; N = 600
    for i in range(N):
        Y = rng.randint(10, 10 ** 7)
        kind = rng.choice(("hyp", "inv2", "sqrt"))
        if kind == "hyp":
            fl, ins, st = hyperbola(Y); top = isqrt(Y)
        elif kind == "inv2":
            fl, ins, st = inv_square(Y); top = int(round((2 * Y) ** (1 / 3))) + 1
        else:
            fl, ins, st = sqrt_curve(Y); top = int(round((Y / 4) ** (1 / 3))) + 1
        top = max(top, 2)
        x_hi = rng.randint(1, top * 2); x_lo = rng.randint(1, x_hi)
        got = hull_count(x_lo, x_hi, fl, ins, st)
        want = sum(fl(c) for c in range(x_lo, x_hi + 1))
        if got != want:
            bad += 1
            if bad <= 5: print(f"FAIL {kind} Y={Y} [{x_lo},{x_hi}] got {got} want {want}")
    print(f"{bad} failures in {N} random tests (against the direct sum)")
    # cost comparison with hull.py on the hyperbola and on Y/r^2, over the ranges the parity code uses
    print("curve        Y        range                 ops(hull.py)  ops(hull2)  V^  = (2Y)^(1/3)(1+ln(Y/4)/6) or 4(6Y)^(1/4)")
    for Y in (10 ** 6, 10 ** 8, 10 ** 10, 10 ** 12):
        fl, ins, st = hyperbola(Y); a, b = int(round((2 * Y) ** (1 / 3))), isqrt(Y)
        hull.Stat.ops = 0; Stat.ops = 0
        t = time.time(); c1 = hull.hull_count(a, b, fl, ins, st); o1 = hull.Stat.ops
        c2 = hull_count(a, b, fl, ins, st); o2 = Stat.ops
        assert c1 == c2
        import math
        print("hyperbola %9d  [%d, %d]  %10d  %10d   %.0f  (%.1fs)" % (Y, a, b, o1, o2, (2 * Y) ** (1 / 3) * (1 + math.log(Y / 4) / 6), time.time() - t))
    for Y in (10 ** 6, 10 ** 8, 10 ** 10, 10 ** 12):
        fl, ins, st = inv_square(Y); a, b = int(round((6 * Y) ** 0.25)), isqrt(Y)
        hull.Stat.ops = 0; Stat.ops = 0
        c1 = hull.hull_count(a, b, fl, ins, st); o1 = hull.Stat.ops
        c2 = hull_count(a, b, fl, ins, st); o2 = Stat.ops
        assert c1 == c2
        print("Y/r^2     %9d  [%d, %d]  %10d  %10d   %.0f" % (Y, a, b, o1, o2, 4 * (6 * Y) ** 0.25))
