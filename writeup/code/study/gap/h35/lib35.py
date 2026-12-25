"""Windows over F_{2^(d j)} defined over the subfield F_{2^d}: G = sum zeta^(e_i) x^i, zeta a primitive (2^d-1)-th root
of unity in F_{2^(dj)} (generates F_{2^d}). Reuses h29's weights and Berlekamp-Massey."""
from lib29 import pari, weights, berlekamp_massey, extend, bm_profile
SPECS = {'C': {6: 0, 5: 0, 1: 1, 0: 0},   # x^6 + x^5 + zeta x + 1
         'D': {6: 0, 3: 1, 1: 0},         # x^6 + zeta x^3 + x
         'F': {6: 0, 5: 1, 3: 0, 0: 0}}   # x^6 + zeta x^5 + x^3 + 1

def window_stats_d(j, d, spec, c_lo=0, c_hi=None):
    r = d * j; Q = 2 ** r
    g = pari(f"ffgen(2^{r}, 'g)"); x = pari("'x"); one = g ** 0
    zeta = one if d == 1 else g ** ((Q - 1) // (2 ** d - 1))
    G = 0 * x
    for i, e in SPECS[spec].items():
        G = G + (zeta ** e) * x ** i
    gp = [g ** i for i in range(r)]
    if c_hi is None: c_hi = Q
    N = PP = IRR = bad = 0
    for c in range(c_lo, c_hi):
        e = 0 * g; cc = c; i = 0
        while cc:
            if cc & 1: e = e + gp[i]
            cc >>= 1; i += 1
        fa = pari.factor(G + e)
        exps = [int(v) for v in fa[1]]
        wy, wz = weights(exps)
        pp = 1 if len(exps) == 1 else 0
        if ((wy - wz) // 2) % 2 != pp: bad += 1
        N += wy - wz; PP += pp; IRR += 1 if exps == [1] else 0
    return N, PP, IRR, bad
