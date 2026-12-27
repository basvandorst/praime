"""Idea 32: thin-strip enumeration with Lenstra's test. Exact integers / rationals only."""
import math, json, sys
from fractions import Fraction as F
from bisect import bisect_left, bisect_right

# ---------- the strip ----------
def in_strip(x, Y, h):
    """Is there an integer y with Y < x*y <= Y+h ?  Exact."""
    return x - (Y % x) <= h            # next multiple of x above Y is Y + (x - Y%x)

def shell(Y, h, z, A):
    """All x in (z, A] carrying a strip point. Exact integers."""
    return [x for x in range(z + 1, A + 1) if in_strip(x, Y, h)]

# ---------- item 1: the trapezoid's reach ----------
def sagitta_exact(Y, x0, L):
    """max over [x0,x0+L] of |chord - Y/x|, exact rational, sampled at integers + the extremum."""
    x1 = x0 + L
    # chord through (x0, Y/x0), (x1, Y/x1); max deviation at x = sqrt(x0*x1)
    def dev(x):
        chord = F(Y, x0) + (F(Y, x1) - F(Y, x0)) * F(x - x0, L)
        return abs(chord - F(Y, x))
    xs = [x0 + i * max(1, L // 32) for i in range(33)] + [int(math.isqrt(x0 * x1))]
    return max(dev(x) for x in xs if x0 <= x <= x1)

def reach(Y, h, x0, Lcap):
    """Largest L <= Lcap with sagitta(L) <= strip width h/x0. Binary search, exact compare."""
    w = F(h, x0)
    lo, hi = 1, Lcap
    if sagitta_exact(Y, x0, lo) > w:
        return 0
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if sagitta_exact(Y, x0, mid) <= w:
            lo = mid
        else:
            hi = mid - 1
    return lo

# ---------- item 2: the two trees ----------
def tree_trapezoid(Y, h, z, A):
    """Leaves of the partition the trapezoid test can certify: step by L*(x) = 2x sqrt(h/Y)."""
    leaves, x = 0, z + 1
    while x <= A:
        L = max(1, int(2 * x * math.sqrt(h / Y)))
        x += L
        leaves += 1
    return leaves

def tree_perfect(Y, h, z, A, sh):
    """Nodes visited by dyadic recursion with an EXACT emptiness oracle (range query on sh)."""
    nodes = 0
    stack = [(z + 1, A)]
    while stack:
        a, b = stack.pop()
        nodes += 1
        lo = bisect_left(sh, a); hi = bisect_right(sh, b)
        if lo == hi:                      # provably empty: dismiss the subtree
            continue
        if a == b:                        # a located point
            continue
        m = (a + b) // 2
        stack.append((a, m)); stack.append((m + 1, b))
    return nodes

# ---------- item 4: the convex difference ----------
def convex_difference_check(Y, h, boxes):
    """#strip in box == #{xy>=Y+1 in box} - #{xy>=Y+h+1 in box}; both regions convex."""
    bad = 0
    for (x1, x2, y1, y2) in boxes:
        direct = sum(1 for x in range(x1, x2 + 1) for y in range(y1, y2 + 1)
                     if Y < x * y <= Y + h)
        ge_lo = sum(1 for x in range(x1, x2 + 1) for y in range(y1, y2 + 1) if x * y >= Y + 1)
        ge_hi = sum(1 for x in range(x1, x2 + 1) for y in range(y1, y2 + 1) if x * y >= Y + h + 1)
        if direct != ge_lo - ge_hi:
            bad += 1
    return bad

def run(Y, tag):
    out = {"Y": Y, "tag": tag}
    lnY = math.log(Y)
    A = math.isqrt(Y)
    z = int(round(Y ** (1 / 3)))
    out["A"], out["z"] = A, z
    for name, h in (("gap", math.ceil(lnY ** 2)),
                    ("nd", max(1, int(round(Y ** 0.25 / math.sqrt(2)))))):
        rec = {"h": h}
        sh = shell(Y, h, z, A)
        rec["S"] = len(sh)
        rec["S_pred"] = h * math.log(A / z)
        rec["S_ratio"] = rec["S"] / rec["S_pred"]
        # P1/P2 at two abscissae
        for lbl, x0 in (("top", A - 1), ("p40", int(Y ** 0.40))):
            Lstar = 2 * x0 * math.sqrt(h / Y)
            cap = max(4, int(20 * Lstar) + 8)
            r = reach(Y, h, x0, cap)
            cell = math.sqrt(x0 ** 3 / Y)
            rec[lbl] = {"x0": x0, "Lstar_pred": Lstar, "reach": r,
                        "reach_over_pred": (r / Lstar) if Lstar else None,
                        "cell": cell, "Lstar_over_cell": Lstar / cell,
                        "pred_ratio_2sqrt_h_over_x": 2 * math.sqrt(h / x0)}
        # P3/P4
        lt = tree_trapezoid(Y, h, z, A)
        rec["tree_trapezoid"] = lt
        rec["tree_trapezoid_pred"] = math.sqrt(Y) * lnY / (12 * math.sqrt(h))
        rec["tree_trap_ratio"] = lt / rec["tree_trapezoid_pred"]
        tp = tree_perfect(Y, h, z, A, sh)
        rec["tree_perfect"] = tp
        rec["tree_perfect_over_S"] = tp / max(1, rec["S"])
        rec["wall"] = Y ** (1 / 3)
        rec["trap_over_wall"] = lt / rec["wall"]
        rec["pred_trap_over_wall"] = Y ** (1 / 6) / math.sqrt(h)
        out[name] = rec
    return out

if __name__ == "__main__":
    Ys = [int(float(a)) for a in sys.argv[1:]] or [10 ** 8]
    res = [run(Y, "main") for Y in Ys]
    print(json.dumps(res, indent=1))
