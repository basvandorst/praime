"""Exact-integer piece machinery for section 316's S, Delta and the floor sum.
Everything a clause depends on is a Python int or Fraction. No floats."""
from fractions import Fraction
from math import isqrt

def icbrt(n):
    if n < 0: raise ValueError
    if n == 0: return 0
    r = int(round(n ** (1.0/3.0))) if n < 2**52 else 1 << ((n.bit_length() + 2)//3)
    while r > 0 and r*r*r > n: r -= 1
    while (r+1)**3 <= n: r += 1
    return r

def ell_of(Y, x0):
    """l = round((x0^4 / Y)^(1/3)), decided by exact integer comparison."""
    num = x0**4
    n = icbrt(num // Y)
    best, bd = n, None
    for c in (n-1, n, n+1, n+2):
        if c < 1: continue
        d = abs(c**3 * Y - num)          # |c^3 - x0^4/Y| * Y, exact
        if bd is None or d < bd: best, bd = c, d
    return best

def piece(Y, x0, M):
    """Returns the exact data of section 316's degree-2 piece at x0, tolerance 1/M."""
    D = x0**3
    l = ell_of(Y, x0)
    nS_minus = nS_plus = 0
    inter = 0
    F = 0                                 # sum of floor(P(t)), exact int
    sum_r = 0                             # sum of r_t, exact int
    for t in range(l):
        N = Y * (x0*x0 - x0*t + t*t)
        q, r = divmod(N, D)
        F += q; sum_r += r
        a = (M*r < D)
        b = (M*(D - r) < D)
        if a: nS_minus += 1
        if b: nS_plus += 1
        if a and b: inter += 1
    return dict(x0=x0, D=D, l=l, M=M,
                nSm=nS_minus, nSp=nS_plus, inter=inter,
                Delta=nS_plus - nS_minus, absS=nS_plus + nS_minus - inter,
                F=F, sum_r=sum_r)

def reconstruct_F(Y, p, Delta_override=None):
    """F from Theorem BR(i)'s route, in exact rationals:
       F = sum P - l/2 - [ sum_{t not in S} psi ] - Delta/2 - E .
       We supply the bulk and E exactly, so the ONLY free input is Delta.
       Returns a Fraction; with the true Delta it must equal p['F'] exactly."""
    D, l = p['D'], p['l']
    sumP = Fraction(0)
    bulk = Fraction(0)                    # sum of psi over t not in S
    Eacc = Fraction(0)                    # E of Theorem BR(i)
    x0, M = p['x0'], p['M']
    for t in range(l):
        N = Y * (x0*x0 - x0*t + t*t)
        r = N % D
        sumP += Fraction(N, D)
        a = (M*r < D); b = (M*(D - r) < D)
        if a and not b:   Eacc += Fraction(r, D)
        elif b and not a: Eacc -= (1 - Fraction(r, D))
        elif a and b:     pass            # excluded by P2; would break BR(i)
        else:             bulk += Fraction(r, D) - Fraction(1, 2)
    Dl = p['Delta'] if Delta_override is None else Delta_override
    return sumP - Fraction(l, 2) - bulk - Fraction(Dl, 2) - Eacc

def Mop(l):
    """Operating tolerance: the corollary's M >= 4 sqrt(l)."""
    s = isqrt(l)
    if s*s < l: s += 1
    return 4*s
