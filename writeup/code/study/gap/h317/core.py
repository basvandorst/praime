"""Section 316's degree-2 piece, its harmonics, Delta, and the harmonic cost H_min.

Object (316): N_t = Y(x0^2 - x0 t + t^2), D = x0^3, r_t = N_t mod D, t < l,
l = round((x0^4/Y)^(1/3)).  Window tolerance 1/M; 349's operating point M = 4*ceil(sqrt(l)).
S_- = {t : M r_t < D},  S_+ = {t : M(D - r_t) < D},  Delta = |S_+| - |S_-|.

Proposition KD (360):  Delta = -(4/pi) sum_{m>=1} sin^2(pi m/M)/m * Im U_m,
U_m = sum_{t<l} e(m r_t / D).

All residues in exact Python ints; harmonic phases from exact integer (m*r_t) mod D.
"""
import math
import numpy as np


def ell(Y, x0):
    return int(round((x0 ** 4 / Y) ** (1.0 / 3.0)))


def residues(Y, x0, L):
    """r_t for t < L, exact integers."""
    D = x0 ** 3
    Ym = Y % D
    out = np.empty(L, dtype=np.int64)
    for t in range(L):
        out[t] = (Ym * (x0 * x0 - x0 * t + t * t)) % D
    return out, D


def mdefault(L):
    return 4 * math.ceil(math.sqrt(L))


def sets(r, D, M):
    sm = (M * r.astype(object) < D)
    sp = (M * (D - r.astype(object)) < D)
    return int(sp.sum()), int(sm.sum())


def delta(r, D, M):
    sp, sm = sets(r, D, M)
    return sp - sm, sp + sm


def harmonics(r, D, H):
    """|U_m| and Im U_m for m = 1..H, phases from exact integer reduction."""
    rr = r.astype(np.int64)
    im = np.empty(H + 1)
    ab = np.empty(H + 1)
    for m in range(1, H + 1):
        ph = (m * rr) % D
        ang = (2.0 * math.pi / D) * ph
        c = np.cos(ang).sum()
        s = np.sin(ang).sum()
        im[m] = s
        ab[m] = math.hypot(c, s)
    return ab, im


def partials(im, M, H):
    """S(H') for H' = 1..H of the KD series."""
    m = np.arange(1, H + 1)
    coef = -(4.0 / math.pi) * np.sin(math.pi * m / M) ** 2 / m
    return np.cumsum(coef * im[1:H + 1])


def hmin(part, D_exact, grid):
    """least grid H with |S(H')-Delta| < 1/2 at every grid H' >= H."""
    ok = [abs(part[h - 1] - D_exact) < 0.5 for h in grid]
    best = None
    for i in range(len(grid)):
        if all(ok[i:]):
            best = grid[i]
            break
    return best
