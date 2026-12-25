"""gapH31: constructive attempts at an indirect curved encoding, tested small.
T1: lattice {u = p v mod q} in a box: count depends on p mod q only; no primality separation.
T2: Dedekind sums s(p, q_i) for three moduli with product > p: mutual information with primality.
T3: Barany-Larman scaling of lattice-hull vertices of a 3-ball: V^{(d-1)/(d+1)} = R^{3/2}.
T4: direct-encoding identity: sum_{n in W} (f*g)(n) = #{(d,e): de in W} weighted.
"""
import numpy as np, math, sys
from fractions import Fraction
from sympy import isprime
from scipy.spatial import ConvexHull

rng = np.random.default_rng(1)
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

# ---------- T1 ----------
def lattice_count(p, q, B):
    # points (u, v), 0 <= u, v < B, with u = p v mod q
    v = np.arange(B)
    u0 = (p * v) % q
    # count u in [0, B) with u = u0 + k q
    return int(np.sum(np.where(u0 < B, (B - 1 - u0) // q + 1, 0)))
q, B = 997, 60
ps = np.arange(100003, 100003 + 4000)
cnt = np.array([lattice_count(int(p), q, B) for p in ps])
same = all(lattice_count(int(p), q, B) == lattice_count(int(p) + q, q, B) for p in ps[:200])
pr = np.array([isprime(int(p)) for p in ps])
# AUC of count as a primality score
def auc(score, label):
    pos = score[label]; neg = score[~label]
    return (np.mean([np.mean(pos > n) + 0.5 * np.mean(pos == n) for n in neg]))
P("T1 lattice-box count depends on p mod q only (200 shifts by q):", same)
P("T1 count range", cnt.min(), cnt.max(), " primes", pr.sum(), " AUC of count vs primality =", round(float(auc(cnt, pr)), 3))
# residue-class check: within a fixed residue class mod q, primes and composites both occur
cls = {}
for p, b in zip(ps, pr):
    cls.setdefault(int(p) % q, []).append(bool(b))
mixed = sum(1 for r, L in cls.items() if any(L) and not all(L))
P("T1 residue classes mod q with both primes and composites:", mixed, "of", len(cls))

# ---------- T2 ----------
def dedekind(a, b):
    # s(a, b) by reciprocity, exact
    a %= b
    if b == 1: return Fraction(0)
    if a == 0: return Fraction(0)
    s = Fraction(0); sign = 1
    while True:
        a %= b
        if a == 0: break
        # s(a,b) = -s(b,a) + (a^2 + b^2 + 1)/(12ab) - 1/4
        s += sign * (Fraction(a * a + b * b + 1, 12 * a * b) - Fraction(1, 4))
        sign = -sign
        a, b = b, a
    return s
mods = (101, 103, 107)  # product 1,113,121 > p range below
ps2 = np.arange(500009, 500009 + 3000)
pr2 = np.array([isprime(int(p)) for p in ps2])
feat = np.array([[float(dedekind(int(p), m)) for m in mods] for p in ps2])
# mutual information between quantised features (8 bins each, joint) and primality
def mi(xq, y):
    xs, inv = np.unique(xq, axis=0, return_inverse=True)
    n = len(y); H = 0.0
    py = np.array([np.mean(~y), np.mean(y)])
    for i in range(len(xs)):
        m = inv == i; px = m.mean()
        for yy in (0, 1):
            pxy = np.mean(m & (y == bool(yy)))
            if pxy > 0: H += pxy * math.log2(pxy / (px * py[yy]))
    return H
bins = np.stack([np.digitize(feat[:, j], np.quantile(feat[:, j], np.linspace(0, 1, 5)[1:-1])) for j in range(3)], 1)
I = mi(bins, pr2)
# null: shuffle labels
null = [mi(bins, rng.permutation(pr2)) for _ in range(20)]
P("T2 Dedekind sums s(p,101),s(p,103),s(p,107): MI with primality =", round(I, 4), " bits; shuffled null mean", round(float(np.mean(null)), 4), "sd", round(float(np.std(null)), 4))
P("T2 entropy of primality:", round(float(-(pr2.mean()*math.log2(pr2.mean()) + (1-pr2.mean())*math.log2(1-pr2.mean()))), 3), "bits")

# ---------- T3 ----------
P("T3 hull vertices of lattice points in a 3-ball (Barany-Larman predicts R^1.5):")
prev = None
for R in (8, 12, 16, 24, 32):
    r = np.arange(-R, R + 1)
    X, Y, Z = np.meshgrid(r, r, r, indexing="ij")
    m = X * X + Y * Y + Z * Z <= R * R
    pts = np.stack([X[m], Y[m], Z[m]], 1).astype(float)
    # keep only points near the boundary to speed the hull
    nrm = (pts ** 2).sum(1)
    pts = pts[nrm >= (R - 2) ** 2]
    h = ConvexHull(pts)
    nv = len(h.vertices)
    P("   R =", R, " vertices", nv, " /R^1.5 =", round(nv / R ** 1.5, 3), " /R^2 =", round(nv / R ** 2, 3))
# plane for comparison
P("T3 plane: hull vertices of lattice points in a disc (predicts R^(2/3)):")
for R in (100, 400, 1600):
    r = np.arange(-R, R + 1)
    X, Y = np.meshgrid(r, r, indexing="ij")
    m = X * X + Y * Y <= R * R
    pts = np.stack([X[m], Y[m]], 1).astype(float)
    nrm = (pts ** 2).sum(1); pts = pts[nrm >= (R - 2) ** 2]
    h = ConvexHull(pts); nv = len(h.vertices)
    P("   R =", R, " vertices", nv, " /R^(2/3) =", round(nv / R ** (2 / 3), 3))

# ---------- T4 ----------
def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]
p0, h = 10007, 20
f = lambda d: (-1) ** (d % 3)
g = lambda e: e % 5
lhs = sum(sum(f(d) * g(n // d) for d in divisors(n)) for n in range(p0 + 1, p0 + h + 1))
rhs = 0
for d in range(1, p0 + h + 1):
    e_lo = p0 // d + 1; e_hi = (p0 + h) // d
    for e in range(e_lo, e_hi + 1):
        rhs += f(d) * g(e)
P("T4 Dirichlet-convolution window sum = weighted divisor-pair shell count:", lhs, rhs, lhs == rhs)
open("tests_output.txt", "w").write("\n".join(out) + "\n")
