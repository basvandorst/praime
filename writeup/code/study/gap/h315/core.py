"""h315 core: the degree-2 piece of section 316, Delta, and the harmonics U_m.

Everything integer-exact: r_t = N_t mod D with Python ints, membership by integer
comparison, Delta as an exact integer.  Phases are formed as ((m*r_t) % D)/D so the
integer reduction happens before any float appears.
"""
import math


def piece(Y, x0):
    """Return (l, D, r) for the degree-2 piece at x0: r[t] = N_t mod D, t < l."""
    D = x0 ** 3
    # l = nearest integer to (x0^4 / Y)^(1/3)
    l = round((x0 ** 4 / Y) ** (1.0 / 3.0))
    if l < 2:
        return None
    r = [(Y * (x0 * x0 - x0 * t + t * t)) % D for t in range(l)]
    return l, D, r


def Mop(l):
    """Operating tolerance of sections 316/349: M = 4*ceil(sqrt l)."""
    return 4 * math.ceil(math.sqrt(l))


def sets(l, D, r, M):
    """S_-, S_+ as index lists, by exact integer comparison (section 316)."""
    Sm = [t for t in range(l) if M * r[t] < D]
    Sp = [t for t in range(l) if M * (D - r[t]) < D]
    return Sm, Sp


def delta_exact(l, D, r, M):
    Sm, Sp = sets(l, D, r, M)
    inter = len(set(Sm) & set(Sp))
    nint = sum(1 for t in range(l) if r[t] == 0)
    return len(Sp) - len(Sm), len(Sm) + len(Sp), inter, nint


def band_x0(Y, n, rng):
    """n values of x0 drawn from the band (sqrt Y, 2 sqrt Y], excluding the first piece."""
    X = math.isqrt(Y)
    out = []
    while len(out) < n:
        x0 = rng.randrange(X + 2, 2 * X + 1)
        if x0 not in out:
            out.append(x0)
    return sorted(out)


def c_of(Y):
    """c = Y - x0^2 at the FIRST piece, and the section-352 family statistic."""
    X = math.isqrt(Y)
    c = Y - X * X
    return X, c
