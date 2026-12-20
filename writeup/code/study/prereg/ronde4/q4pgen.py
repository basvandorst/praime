import random
import sys


def clmul(a, b):
    r = 0
    i = 0
    while b:
        if b & 1:
            r ^= a << i
        b >>= 1
        i += 1
    return r


def deg(a):
    return a.bit_length() - 1


def rem(f, g):
    dg = deg(g)
    while deg(f) >= dg:
        f ^= g << (deg(f) - dg)
    return f


def irr(f):
    d = deg(f)
    if d < 1:
        return False
    for e in range(1, d // 2 + 1):
        for low in range(1 << e):
            if rem(f, (1 << e) | low) == 0:
                return False
    return True


TT = 6
Q = 7
CUB = [p for p in range(8, 128) if irr(p) and 3 <= deg(p) <= 6]


def c2class(h, k):
    return (rem(h, Q) == 0) + (rem(k, Q) == 0) + (rem(h ^ k, Q) == 0)


def ok(h, k, n):
    if h == 0 or k == 0 or h == k:
        return False
    if deg(h) >= n or deg(k) >= n:
        return False
    return c2class(h, k) > 0


def make(a, b, n):
    h, k = clmul(TT, a), clmul(TT, b)
    return (h, k) if ok(h, k, n) else None


def want(rng, dlo, dhi, cls, common, n):
    for _ in range(4000):
        da = rng.randint(dlo, dhi)
        db = rng.randint(dlo, dhi)
        a = (1 << da) | rng.getrandbits(da) if da else 1
        b = (1 << db) | rng.getrandbits(db) if db else 1
        if common:
            p = CUB[rng.randrange(len(CUB))]
            da = max(1, da - deg(p))
            db = max(1, db - deg(p))
            a = clmul((1 << da) | rng.getrandbits(da), p)
            b = clmul((1 << db) | rng.getrandbits(db), p)
        if cls == "h" and not (rem(a, Q) == 0 and rem(b, Q) != 0):
            continue
        if cls == "k" and not (rem(b, Q) == 0 and rem(a, Q) != 0):
            continue
        if cls == "s" and not (rem(a ^ b, Q) == 0 and rem(a, Q) != 0):
            continue
        if cls == "all" and not (rem(a, Q) == 0 and rem(b, Q) == 0):
            continue
        p = make(a, b, n)
        if p is None:
            continue
        if cls == "h" and c2class(*p) != 1:
            continue
        if cls == "all" and c2class(*p) != 3:
            continue
        if common and deg(gcdpoly(p[0], p[1])) < 5:
            continue
        return p
    return None


def gcdpoly(a, b):
    while b:
        a, b = b, rem(a, b)
    return a


def build(n, target, maxdeg, seed):
    rng = random.Random(seed)
    seen = set()
    out = []
    bands = []
    top = maxdeg
    bands.append((1, 6))
    bands.append((5, 10))
    bands.append((9, max(9, top - 4)))
    bands.append((max(4, top - 6), top))
    plan = []
    for lo, hi in bands:
        for cls in ("h", "k", "s", "all"):
            plan.append((lo, hi, cls, False))
        plan.append((lo, hi, "s", True))
        plan.append((lo, hi, "h", True))
    i = 0
    while len(out) < target:
        lo, hi, cls, common = plan[i % len(plan)]
        i += 1
        if i > 200 * target:
            break
        p = want(rng, lo, hi, cls, common, n)
        key = frozenset((p[0], p[1], p[0] ^ p[1]))
        if p is None or key in seen:
            continue
        seen.add(key)
        out.append(p)
    return out


if __name__ == "__main__":
    n = int(sys.argv[1])
    target = int(sys.argv[2])
    maxdeg = int(sys.argv[3])
    seed = int(sys.argv[4])
    for h, k in build(n, target, maxdeg, seed):
        print(h, k)
