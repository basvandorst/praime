"""Lattice points under a convex decreasing curve by walking the lower convex hull of the
OUTSIDE lattice points (those strictly above the curve), leftwards, with Stern-Brocot
refinement and accelerated runs.

count(x_lo, x_hi) = sum_{c=x_lo}^{x_hi} floor(f(c)).
inside(x, y): y <= f(x) (exact integers).  steeper(x, dx, dy): |f'(x)| > dy/dx (exact).
"""
from math import isqrt

class Stat:
    ops = 0
    direct = 0

def hull_count(x_lo, x_hi, fl, inside, steeper):
    if x_hi < x_lo:
        return 0
    x = x_hi
    y = fl(x) + 1                 # P = (x, y) is the lowest outside point of column x
    total = 0
    inC = lambda a, b: not inside(a, b)
    lo = (1, 0)
    stack = [(0, 1)]
    while x > x_lo:
        Stat.ops += 1
        # flat edges
        if inC(x - 1, y):
            total += y - 1
            x -= 1
            continue
        # current hi must be feasible; drop infeasible ones (they become lo)
        while not inC(x - stack[-1][0], y + stack[-1][1]):
            lo = stack.pop()
            Stat.ops += 1
        # refine between lo (infeasible, ray never re-enters) and hi (feasible)
        while True:
            Stat.ops += 1
            hi = stack[-1]
            m = (lo[0] + hi[0], lo[1] + hi[1])
            if x - m[0] < x_lo:
                break
            if inC(x - m[0], y + m[1]):
                stack.append(m)
            else:
                if steeper(x - m[0], m[0], m[1]):
                    break           # ray m never re-enters: hi is the edge
                # run on the lo side: lo + k*hi infeasible and curve flatter at its end, for k < K
                def ok(k):
                    d = (lo[0] + k * hi[0], lo[1] + k * hi[1])
                    if x - d[0] < x_lo:
                        return False
                    return (not inC(x - d[0], y + d[1])) and (not steeper(x - d[0], d[0], d[1]))
                k = 1
                while ok(2 * k):
                    k *= 2
                    Stat.ops += 1
                a, b = k, 2 * k
                while b - a > 1:
                    mid = (a + b) // 2
                    if ok(mid):
                        a = mid
                    else:
                        b = mid
                    Stat.ops += 1
                lo = (lo[0] + a * hi[0], lo[1] + a * hi[1])
        hi = stack[-1]
        if hi[0] == 0 or x - hi[0] < x_lo:
            break
        dx, dy = hi
        total += dx * (y - 1) + (dx - 1) * (dy + 1) // 2
        x -= dx
        y += dy
    Stat.direct += x - x_lo + 1
    for c in range(x_lo, x + 1):
        total += fl(c)
    return total


def hyperbola(Y):
    return (lambda x: Y // x,
            lambda x, y: x * y <= Y,
            lambda x, dx, dy: Y * dx > dy * x * x)

def inv_square(Y):          # b = Y / r^2
    return (lambda r: Y // (r * r),
            lambda r, b: b * r * r <= Y,
            lambda r, dx, dy: 2 * Y * dx > dy * r ** 3)

def sqrt_curve(Y):          # r = sqrt(Y / b)
    return (lambda b: isqrt(Y // b),
            lambda b, r: r * r * b <= Y,
            lambda b, dx, dy: Y * dx * dx > 4 * dy * dy * b ** 3)


if __name__ == "__main__":
    import random, sys
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
    bad = 0
    N = 600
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
        x_hi = rng.randint(1, top * 2)
        x_lo = rng.randint(1, x_hi)
        got = hull_count(x_lo, x_hi, fl, ins, st)
        want = sum(fl(c) for c in range(x_lo, x_hi + 1))
        if got != want:
            bad += 1
            if bad <= 5:
                print(f"FAIL {kind} Y={Y} [{x_lo},{x_hi}] got {got} want {want}")
    print(f"{bad} failures in {N} tests")
