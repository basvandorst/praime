"""Audit of the powers-of-ten grid. Exact integers throughout."""
from math import isqrt
import json, random, sys

def piece(Y):
    x0 = isqrt(Y); c = Y - x0*x0
    l  = max(8, round(Y**(2.0/7.0)))
    M  = max(2, round(l**0.5))
    return x0, c, l, M

def sets_first_piece(Y):
    """S_- and S_+ at the first piece x in [x0, x0+l), exact integer tests."""
    x0, c, l, M = piece(Y)
    Sm, Sp = [], []
    for t in range(l):
        D = x0 + t
        r = Y % D                     # = (t^2+c) mod D, exactly
        if M * r < D:       Sm.append((t, r, D))
        if M * (D - r) < D: Sp.append((t, r, D))
    return x0, c, l, M, Sm, Sp

def forced_T(Y):
    """Predicted forced-segment length from D3: floor(sqrt(x0/M - c)), else 0."""
    x0, c, l, M = piece(Y)
    v = x0 // M - c
    return isqrt(v) if v > 0 else 0

def forced_measured(Y):
    """Longest initial run t = 0,1,2,... all in S_-."""
    x0, c, l, M, Sm, Sp = sets_first_piece(Y)
    inS = {t for t, _, _ in Sm}
    n = 0
    while n in inS: n += 1
    return n, len(Sm), len(Sp), l, M, x0, c

def Qstat(Y, side='-'):
    """337's Q on the leftover after removing the forced initial segment."""
    x0, c, l, M, Sm, Sp = sets_first_piece(Y)
    T = forced_T(Y)
    pts = Sm if side == '-' else Sp
    rest = [(t, r, D) for (t, r, D) in pts if t >= T]
    if len(rest) < 8: return None, len(rest)
    from fractions import Fraction
    if side == '-': s = sum(Fraction(r, D) - Fraction(1, 2) for _, r, D in rest)
    else:           s = sum(Fraction(D - r, D) - Fraction(1, 2) for _, r, D in rest)
    import math
    return abs(float(s)) / math.sqrt(len(rest)/12.0), len(rest)

def Vn2(Y):
    """V/n^2 at the band top, n = l: V = n^2 iff the rotation has not closed.
       ||beta|| = c/x0^2 ; rotation closes once n*||beta|| ~ 1."""
    x0, c, l, M = piece(Y)
    from fractions import Fraction
    beta = Fraction(Y, x0*x0)          # = 1 + c/x0^2, exact
    frac = beta - 1                    # distance to the integer 1
    # exact variance of the sawtooth sum along the rotation, second form of 344
    # V = n + 12 sum_{d<n}(n-d) B2({d*frac})
    n = l
    tot = Fraction(n)
    for d in range(1, n):
        u = (frac * d) % 1
        tot += 12 * (n - d) * (u*u - u + Fraction(1,6))
    return float(tot) / (n*n), float(frac), (float(1/frac) if frac else float('inf')), n
