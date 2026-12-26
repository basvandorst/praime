# gapH145: C = E_Haar min_{v in L \ 0} (u^2 + |w|) via inclusion-exclusion on primitive points
# P(B_t empty) = 1 - 3A/pi^2 + E2 - E3 for area A < 4 (at most 3 primitive pairs), then C = int_0^T P dt.
import numpy as np, json, sys
from scipy import integrate
PI2 = np.pi ** 2

def overlap(s, L1, L2):
    # length of {y : |y| <= L1/2, |s - y| <= L2/2}
    lo = max(-L1 / 2, s - L2 / 2); hi = min(L1 / 2, s + L2 / 2)
    return max(0.0, hi - lo)

def g2_integrand(u2, u1, s):
    a1 = 1 - u1 * u1; a2 = 1 - u2 * u2
    L1 = 2 * abs(u1) * a2; L2 = 2 * abs(u2) * a1
    if L1 <= 0 or L2 <= 0: return 0.0
    return overlap(s, L1, L2) / (abs(u1) * abs(u2))

def G2(s):
    # measure of {(v,w) in B1 x B1 : det(v,w) = s}, B1 = {u^2 + |y| <= 1}; symmetric in signs of u1,u2 -> 4 x quadrant
    val, err = integrate.dblquad(g2_integrand, 0, 1, 0, 1, args=(s,), epsabs=1e-11, epsrel=1e-11)
    return 4 * val

def seg_len(lo, hi):
    return max(0.0, hi - lo)

def g3_integrand(u2, u1, s):
    # det = u1*y2 - u2*y1 = s -> y2 = (s + u2*y1)/u1 ; weight 1/|u1| ; constraints on y1:
    # |y1| <= a1, |y2| <= a2, and (|y1+y2| <= 1-(u1+u2)^2) or separately (|y1-y2| <= 1-(u1-u2)^2); return sum of both lengths
    if abs(u1) < 1e-12: return 0.0
    a1 = 1 - u1 * u1; a2 = 1 - u2 * u2
    tot = 0.0
    for sign in (+1, -1):
        c = 1 - (u1 + sign * u2) ** 2
        if c <= 0: continue
        # y2 = p + q*y1 with p = s/u1, q = u2/u1 ; constraint |y1 + sign*y2| <= c
        p = s / u1; q = u2 / u1
        lo, hi = -a1, a1
        # |p + q y1| <= a2
        if abs(q) < 1e-14:
            if abs(p) > a2: continue
        else:
            l2 = (-a2 - p) / q; h2 = (a2 - p) / q
            if l2 > h2: l2, h2 = h2, l2
            lo = max(lo, l2); hi = min(hi, h2)
        # |y1 + sign*(p + q y1)| <= c  -> |(1 + sign q) y1 + sign p| <= c
        m = 1 + sign * q; b = sign * p
        if abs(m) < 1e-14:
            if abs(b) > c: continue
        else:
            l3 = (-c - b) / m; h3 = (c - b) / m
            if l3 > h3: l3, h3 = h3, l3
            lo = max(lo, l3); hi = min(hi, h3)
        tot += seg_len(lo, hi)
    return tot / abs(u1)

def G3(s):
    # full square in (u1,u2) (no sign symmetry reduction because of v+w, v-w: but (u1,u2)->(-u1,-u2) with y->-y maps det to det, body symmetric: factor 2)
    val, err = integrate.dblquad(g3_integrand, -1, 1, -1, 1, args=(s,), epsabs=1e-11, epsrel=1e-11)
    return val

def P_empty(t):
    A = (8 / 3) * t ** 1.5
    P = 1 - 3 * A / PI2
    t1 = (3 / 4) ** (2 / 3)
    if t > t1:
        s = t ** (-1.5)
        E2 = (3 / (2 * PI2)) * t ** 1.5 * G2(s)
        E3 = (1 / (2 * PI2)) * t ** 1.5 * G3(s)
        P += E2 - E3
    return P

if __name__ == "__main__":
    T = (3 / 2) ** (2 / 3); t1 = (3 / 4) ** (2 / 3)
    # part 1 analytic
    C1 = t1 - (16 / (5 * PI2)) * t1 ** 2.5
    # part 2 numerical on [t1, T]
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 64
    xs, ws = np.polynomial.legendre.leggauss(n)
    ts = 0.5 * (T - t1) * xs + 0.5 * (T + t1)
    vals = []
    for t in ts:
        vals.append(P_empty(t))
    vals = np.array(vals)
    C2 = 0.5 * (T - t1) * np.dot(ws, vals)
    C = C1 + C2
    I = 2.712521697793
    cprime = 2 ** (4 / 3) * I / PI2
    res = dict(n=n, T=T, t1=t1, C1=C1, C2=C2, C=C, cprime_from_I=cprime, diff=C - cprime,
               P_at_T=float(P_empty(T * 0.999999)), samples=[(float(t), float(v)) for t, v in zip(ts[::8], vals[::8])])
    print(json.dumps(res, indent=1))
    json.dump(res, open(f"siegel_C_{n}.json", "w"), indent=1)
