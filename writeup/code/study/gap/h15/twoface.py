"""Window pair count P(W) = #{a<b: ab in (p,p+h]} two ways: pure hull (two full S_hyp-type sums)
and two-faced (residues p mod a for a<=z, hull on the band (z, sqrt]). Ops via hull.Stat plus
explicit counts for direct columns / residues."""
import sys, math, random, json, time
from math import isqrt
from hull import hull_count, hyperbola, Stat

def icbrt(n):
    r = int(round(n ** (1/3)))
    while r**3 > n: r -= 1
    while (r+1)**3 <= n: r += 1
    return r

def F_hull(Y, lo, hi):
    """sum_{a=lo}^{hi} Y//a by the hull (hi <= sqrt Y assumed)."""
    if hi < lo: return 0
    fl, ins, st = hyperbola(Y)
    return hull_count(lo, hi, fl, ins, st)

def F_pure(Y, s):
    """sum_{a=1}^{s} Y//a: direct columns below 2(2Y)^(1/3), hull above (repo's S_hyp)."""
    xmin = min(s + 1, 2 * icbrt(2 * Y) + 1)
    tot = sum(Y // a for a in range(1, xmin)); Stat.ops += xmin - 1
    if xmin <= s: tot += F_hull(Y, xmin, s)
    return tot

def tri(n): return n * (n + 1) // 2

def P_pure(p, h):
    A2, A1 = isqrt(p + h), isqrt(p)
    return (F_pure(p + h, A2) - tri(A2)) - (F_pure(p, A1) - tri(A1))

def P_two(p, h, z):
    A2, A1 = isqrt(p + h), isqrt(p)
    z = min(z, A1)
    # residue part: sum_{a<=z} [ (p+h)//a - p//a ] = sum floor(((p mod a)+h)/a)  (proved: p = qa + r)
    res = sum(((p % a) + h) // a for a in range(1, z + 1)); Stat.ops += z
    band = F_hull(p + h, z + 1, A2) - F_hull(p, z + 1, A1)
    return res + band - (tri(A2) - tri(A1))

def P_brute(p, h):
    c = 0
    for n in range(p + 1, p + h + 1):
        s = isqrt(n)
        for a in range(1, s + 1):
            if n % a == 0 and a * a < n: c += 1
    return c

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "verify":
        random.seed(1); x = 10**8; bad = 0; n = 0
        for _ in range(300):
            p = random.randrange(x, 2 * x); h = random.choice([1, 5, 18, 50, 100])
            b = P_brute(p, h); a1 = P_pure(p, h)
            for z in (icbrt(2 * p), int(p ** (5/12)), 5000, 17):
                if P_two(p, h, z) != b: bad += 1
                n += 1
            if a1 != b: bad += 1
            n += 1
        print("verify x=1e8: comparisons", n, "failures", bad)
    else:
        rows = []
        for e in (8, 10, 12):
            x = 10**e; random.seed(e)
            for h in (round(math.log(x)), 100, 10**4):
                ps = [random.randrange(x, x + x // 10) for _ in range(3)]
                for name, fn in (("pure", lambda p: P_pure(p, h)),
                                 ("z=(2x)^1/3", lambda p: P_two(p, h, icbrt(2 * p))),
                                 ("z=x^5/12", lambda p: P_two(p, h, int(p ** (5/12))))):
                    ops = 0; t = time.time(); vals = []
                    for p in ps:
                        Stat.ops = 0; vals.append(fn(p)); ops += Stat.ops
                    rows.append((e, h, name, ops / 3, (time.time() - t) / 3, vals))
                    print("x=1e%d h=%d %-12s ops/window %.3g  ops/x^(1/3) %.2f  s %.2f  vals %s" % (e, h, name, ops/3, ops/3/x**(1/3), (time.time()-t)/3, vals), flush=True)
        json.dump(rows, open("ops.json", "w"))
