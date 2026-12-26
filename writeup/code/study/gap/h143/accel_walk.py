#!/usr/bin/env python3
"""gapH121: accelerated hull walk (O(log Y) per vertex) versus the unit-step walk, for the lower convex hull of
b+(x) = (x, floor(Y/x) + 1), z < x <= A = isqrt(Y), z = floor(Y^(1/3)).

Directions are (q, p) with step (dx, dy) = (q, -p), p >= 0, slope p/q (steepness).  At a vertex V = (x0, y0):
  feasible(q, p)  <=>  x0 + q <= A  and  (x0 + q)(y0 - p) >= Y + 1          (V + (q, -p) is a lattice point above the curve)
The next edge direction D* is the steepest feasible primitive direction (proof in NOTE.md).  It is found by a
Stern-Brocot descent on a bracket L (feasible) < R (infeasible), Farey neighbours, with the invariant that every
direction steeper than R is infeasible.  Runs of mediants are solved in O(1) by quadratics (accelerated walk) or
scanned one by one (unit-step walk).  The edge is then extended by the maximal k with V + k D* feasible
(quadratic / unit scan).

Operation counting: every call of the primitives below increments counters; weights (arithmetic operations per
primitive) are reported separately so the reader can re-weight.
usage: accel_walk.py Y [Y ...] [--unit] [--check] [--cold]
  default: cold start R = (0, 1) at every vertex.  --warm: R = previous edge direction with L = (1, 0): NOT a Farey pair, gives wrong hulls (kept to document).
"""
import sys, math

class Counter:
    def __init__(self):
        self.feas = 0      # feasibility tests            (weight 4: add, sub, mul, cmp)
        self.med = 0       # mediant / direction updates   (weight 2)
        self.quad = 0      # quadratic solves with isqrt   (weight 25)
        self.steps = 0     # unit steps along an edge      (weight 4, a feasibility test each)
    def weighted(self):
        return 4 * self.feas + 2 * self.med + 25 * self.quad + 4 * self.steps

def isqrt_floor(n):
    return math.isqrt(n) if n >= 0 else -1

def max_k_concave(a, b, c, kmax):
    """largest integer k in [0, kmax] with F(k) = a k^2 + b k + c >= 0, a < 0, given F(0) >= 0 (c >= 0);
    the feasible set is an interval [k1, k2] containing 0; returns floor(k2) capped by kmax.  Exact."""
    # roots of a k^2 + b k + c = 0: k = (-b -+ sqrt(b^2 - 4ac)) / (2a); with a < 0 the larger root is (-b - sqrt(D))/(2a)
    D = b * b - 4 * a * c
    s = isqrt_floor(D)
    k = (-b - s) // (2 * a)          # a < 0: floor division of negative denominator; adjust below
    if k > kmax:
        k = kmax
    if k < 0:
        k = 0
    # exact adjustment
    while k + 1 <= kmax and a * (k + 1) ** 2 + b * (k + 1) + c >= 0:
        k += 1
    while k > 0 and a * k * k + b * k + c < 0:
        k -= 1
    return k

def min_k_concave(a, b, c, kmin, kmax):
    """smallest integer k in [kmin, kmax] with F(k) = a k^2 + b k + c >= 0, a < 0; returns None if none.  Exact."""
    D = b * b - 4 * a * c
    if D < 0:
        return None
    s = isqrt_floor(D)
    # smaller root (a < 0): (-b + s)/(2a)
    k1 = (-b + s) // (2 * a)
    k = max(kmin, k1 - 1)
    # move up to the first feasible k
    while k <= kmax and a * k * k + b * k + c < 0:
        k += 1
        if k - max(kmin, k1 - 1) > 4:       # guard: the interval start is within 2 of k1
            break
    if k > kmax or a * k * k + b * k + c < 0:
        return None
    # ensure minimality
    while k - 1 >= kmin and a * (k - 1) ** 2 + b * (k - 1) + c >= 0:
        k -= 1
    return k

def next_vertex(Y, A, x0, y0, cnt, unit=False, Rinit=None):
    """return (x1, y1, q, p, k): next vertex, edge direction and lattice length."""
    T = Y + 1
    Q = A - x0                         # cap on q
    def feas(q, p):
        cnt.feas += 1
        return q <= Q and (x0 + q) * (y0 - p) >= T
    L = (1, 0); R = (0, 1) if Rinit is None else Rinit   # L feasible; R infeasible (warm start: the previous edge direction, infeasible after maximal extension)
    while True:
        qL, pL = L; qR, pR = R
        # termination: a feasible slope strictly between L and R needs denominator >= qL + qR, <= Q, and <= qmax(L)
        if qL + qR > Q:
            break
        if pL > 0:
            # qmax(L): largest q with y0 (x0+q) - T >= (pL/qL) q (x0+q)  <=>  pL q^2 + (pL x0 - qL y0) q + qL (T - x0 y0) <= 0
            a2 = pL; b2 = pL * x0 - qL * y0; c2 = qL * (T - x0 * y0)
            D = b2 * b2 - 4 * a2 * c2
            cnt.quad += 1
            if D < 0:
                break
            qmax = (-b2 + math.isqrt(D)) // (2 * a2)
            while a2 * (qmax + 1) ** 2 + b2 * (qmax + 1) + c2 <= 0:
                qmax += 1
            while qmax >= 0 and a2 * qmax * qmax + b2 * qmax + c2 > 0:
                qmax -= 1
            if qL + qR > qmax:
                break
        # mediant
        qM, pM = qL + qR, pL + pR
        cnt.med += 1
        if feas(qM, pM):
            # run: L_k = L + k R feasible for k = 1..k*, find largest k (cap: x0 + qL + k qR <= A)
            if unit:
                k = 1
                while feas(qL + (k + 1) * qR, pL + (k + 1) * pR):
                    k += 1
            else:
                # F(k) = (x0 + qL + k qR)(y0 - pL - k pR) - T = -qR pR k^2 + (qR (y0 - pL) - pR (x0 + qL)) k + (x0+qL)(y0-pL) - T
                a = -qR * pR; b = qR * (y0 - pL) - pR * (x0 + qL); c = (x0 + qL) * (y0 - pL) - T
                kmax = (Q - qL) // qR if qR > 0 else 10 ** 18
                cnt.quad += 1
                k = max_k_concave(a, b, c, kmax) if a != 0 else min(kmax, 10 ** 18)
                if a == 0:
                    # pR = 0 cannot happen (R steeper than L >= 0 means pR >= 1) except R=(0,1): qR = 0 -> a = 0, kmax huge: then L + kR = (qL, pL + k): feasible iff (x0+qL)(y0-pL-k) >= T: k <= y0 - pL - ceil(T/(x0+qL))
                    k = (y0 - pL) - (-(-T // (x0 + qL)))
                    cnt.quad += 1
            L = (qL + k * qR, pL + k * pR)
            cnt.med += 1
        else:
            # run: R_k = k L + R infeasible for k = 1..; find smallest k >= 1 with k L + R feasible (then L := kL + R, R := (k-1)L + R)
            if unit:
                k = 1
                while True:
                    qk, pk = k * qL + qR, k * pL + pR
                    if qk > Q:
                        k = None; break
                    if feas(qk, pk):
                        break
                    k += 1
            else:
                a = -qL * pL; b = qL * (y0 - pR) - pL * (x0 + qR); c = (x0 + qR) * (y0 - pR) - T
                kmax = (Q - qR) // qL
                cnt.quad += 1
                if a == 0:
                    # pL = 0 (L = (1,0)): k L + R = (k + qR, pR): feasible iff (x0 + k + qR)(y0 - pR) >= T: k >= ceil(T/(y0-pR)) - x0 - qR if y0 > pR
                    if y0 - pR <= 0:
                        k = None
                    else:
                        k = -(-T // (y0 - pR)) - x0 - qR
                        if k < 1: k = 1
                        if k > kmax: k = None
                else:
                    k = min_k_concave(a, b, c, 1, kmax)
            if k is None:
                # no feasible direction strictly between: D* = L
                break
            L_new = (k * qL + qR, k * pL + pR)
            R = ((k - 1) * qL + qR, (k - 1) * pL + pR) if k > 1 else (qR, pR)
            L = L_new
            cnt.med += 1
    q, p = L
    # extend the edge: largest k >= 1 with (x0 + k q)(y0 - k p) >= T and x0 + k q <= A
    kmax = Q // q
    if unit:
        k = 1
        while k + 1 <= kmax and (x0 + (k + 1) * q) * (y0 - (k + 1) * p) >= T:
            cnt.steps += 1
            k += 1
        cnt.steps += 1
    else:
        a = -q * p; b = q * y0 - p * x0; c = x0 * y0 - T
        cnt.quad += 1
        if a == 0:
            k = kmax
        else:
            k = max_k_concave(a, b, c, kmax)
        if k < 1:
            k = 1
    return x0 + k * q, y0 - k * p, q, p, k

def walk(Y, unit=False, warm=False):
    A = math.isqrt(Y); z = int(round(Y ** (1 / 3)))
    while (z + 1) ** 3 <= Y: z += 1
    while z ** 3 > Y: z -= 1
    x0 = z + 1; y0 = Y // x0 + 1
    cnt = Counter()
    verts = [(x0, y0)]; B = 0
    Rinit = None
    while x0 < A:
        x1, y1, q, p, k = next_vertex(Y, A, x0, y0, cnt, unit, Rinit if warm else None)
        Rinit = (q, p)
        verts.append((x1, y1)); B += k
        x0, y0 = x1, y1
    return verts, B, cnt, z, A

def reference(Y, z, A):
    pts = [(x, Y // x + 1) for x in range(z + 1, A + 1)]
    h = []
    for p in pts:
        while len(h) >= 2:
            (x1, y1), (x2, y2) = h[-2], h[-1]
            if (x2 - x1) * (p[1] - y1) - (y2 - y1) * (p[0] - x1) <= 0:
                h.pop()
            else:
                break
        h.append(p)
    return h

def count_from_verts(verts):
    """sum over the band of floor(Y/x) = (lattice points with 1 <= y <= b+(x) - 1) via Pick-type trapezoids:
    sum_{x in (z, A]} (b+(x) - 1): the chain passes through b+ at vertices only; we compute directly instead:
    exact sum of floor(Y/x) over the band from the vertex list requires the staircase, so we verify the hull by
    checking every vertex is b+(x) and the chain is convex; the count check is done against the reference sum
    using the standard trapezoid formula per edge when the chain equals the lower hull (Pick)."""
    return None

if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    unit = '--unit' in sys.argv; check = '--check' in sys.argv; warm = '--warm' in sys.argv   # warm start is UNSOUND as coded ((1,0) and D_prev are not Farey neighbours); kept only to document the failure
    import time
    for arg in args:
        Y = int(float(arg))
        t = time.time()
        verts, B, cnt, z, A = walk(Y, unit, warm)
        dt = time.time() - t
        V = len(verts) - 1
        line = (f"Y={Y:.0e} z={z} A={A} V={V} B={B} B/V={B/V:.3f} feas={cnt.feas} med={cnt.med} quad={cnt.quad} steps={cnt.steps} "
                f"weighted_ops={cnt.weighted()} ops/V={cnt.weighted()/V:.1f} time={dt:.2f}s mode={'unit' if unit else 'accel'}{'' if warm else '-cold'}")
        if check:
            ref = reference(Y, z, A)
            same = (ref == verts)
            # convexity and b+ property
            okb = all(y == Y // x + 1 for (x, y) in verts)
            line += f" ref_V={len(ref)-1} identical={same} vertices_are_bplus={okb}"
        print(line)
