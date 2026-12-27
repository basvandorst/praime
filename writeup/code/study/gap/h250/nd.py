"""Idea 26: near-divisor hardness equivalences. Exact integers only."""
import json, math, random, sys
from sympy import divisors, primerange

def nd_set(Y, M, A=None):
    """{x <= A : ||Y/x|| < 1/M}, exact: M*min(r,x-r) < x."""
    if A is None: A = math.isqrt(Y)
    out = []
    for x in range(1, A + 1):
        r = Y % x
        if M * min(r, x - r) < x: out.append(x)
    return out

def rect_set(Y, H, A=None):
    """{x <= A : x | N for some N, |N-Y| < H}  (idea 26's rectangular window)."""
    if A is None: A = math.isqrt(Y)
    out = []
    for x in range(1, A + 1):
        # nearest multiple of x to Y
        r = Y % x
        if min(r, x - r) < H: out.append(x)
    return out

def test_T1(scales, per=70):
    """ND(Y, M>=A) == divisors of Y below A, exact."""
    bad = 0; n = 0
    rnd = random.Random(11)
    for Y0 in scales:
        for _ in range(per):
            Y = rnd.randrange(Y0, 2 * Y0)
            A = math.isqrt(Y); M = A  # M >= A
            nd = nd_set(Y, M, A)
            dv = [d for d in divisors(Y) if d <= A]
            n += 1
            if nd != dv: bad += 1
    return {"tested": n, "failures": bad}

def test_T2(scales, per=12, xs=1200):
    """x in ND(Y,M) <=> exists N, x|N, |N-Y| < x/M  -- exact rational test."""
    bad = 0; n = 0
    rnd = random.Random(23)
    for Y0 in scales:
        for _ in range(per):
            Y = rnd.randrange(Y0, 2 * Y0); A = math.isqrt(Y)
            for _ in range(xs):
                x = rnd.randrange(1, A + 1); M = rnd.choice([3, 10, 97, 1000, A])
                r = Y % x
                lhs = M * min(r, x - r) < x            # ||Y/x|| < 1/M
                # rhs: exists multiple N of x with M*|N-Y| < x
                q = Y // x
                rhs = any(M * abs(x * (q + j) - Y) < x for j in (0, 1))
                n += 1
                if lhs != rhs: bad += 1
    return {"tested": n, "failures": bad}

def sizes(Y0, Ms, per=20, seed=5):
    rnd = random.Random(seed); rows = []
    for _ in range(per):
        Y = rnd.randrange(Y0, 2 * Y0); A = math.isqrt(Y)
        r = {"Y": Y, "A": A}
        for M in Ms:
            nd = len(nd_set(Y, M, A))
            rc = len(rect_set(Y, A / M, A))
            r["nd_%d" % M] = nd; r["rect_%d" % M] = rc
        rows.append(r)
    return rows

def balance(Y0, per=8, seed=9):
    """min_M [M + |ND(Y,M)|] and the argmin, against 2 sqrt2 Y^(1/4)."""
    rnd = random.Random(seed); out = []
    for _ in range(per):
        Y = rnd.randrange(Y0, 2 * Y0); A = math.isqrt(Y)
        best = None
        # scan M on a log grid around sqrt(2) Y^(1/4)
        M0 = math.sqrt(2) * Y ** 0.25
        grid = sorted({max(2, int(M0 * f)) for f in
                       (0.15, 0.25, 0.4, 0.6, 0.8, 1.0, 1.25, 1.6, 2.5, 4.0, 6.5)})
        for M in grid:
            c = M + len(nd_set(Y, M, A))
            if best is None or c < best[1]: best = (M, c)
        out.append({"Y": Y, "Mstar": best[0], "cost": best[1],
                    "ref_cost": 2 * math.sqrt(2) * Y ** 0.25,
                    "ref_M": M0})
    return out

def bandwindow(Y0, M=100, per=5, seed=13):
    """C7: band divisors of the integers in (Y-H, Y+H), band = (Y^(1/3), A]."""
    rnd = random.Random(seed); out = []
    for _ in range(per):
        Y = rnd.randrange(Y0, 2 * Y0); A = math.isqrt(Y)
        H = A / M; z = int(round(Y ** (1 / 3)))
        lo, hi = int(math.ceil(Y - H)), int(math.floor(Y + H))
        tot = 0
        for N in range(lo, hi + 1):
            tot += sum(1 for d in divisors(N) if z < d <= A)
        out.append({"Y": Y, "H": H, "nint": hi - lo + 1, "total": tot,
                    "pred": 2 * H * math.log(A / z)})
    return out

if __name__ == "__main__":
    what = sys.argv[1]
    scales = [10**8, 10**10, 10**12]
    if what == "T1": print(json.dumps(test_T1(scales), indent=1))
    elif what == "T2": print(json.dumps(test_T2(scales), indent=1))
    elif what == "sizes":
        res = {str(Y0): sizes(Y0, [10, 32, 100, 316, 1000]) for Y0 in scales}
        json.dump(res, open("sizes.json", "w")); print("ok")
    elif what == "bal":
        res = {str(Y0): balance(Y0) for Y0 in scales}
        json.dump(res, open("bal.json", "w")); print("ok")
    elif what == "band":
        res = {str(Y0): bandwindow(Y0) for Y0 in scales}
        json.dump(res, open("band.json", "w")); print(json.dumps(res, indent=1))
