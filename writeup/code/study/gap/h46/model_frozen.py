"""Edge probability of the lattice-line model (PROOF.md, Definition after Lemma 2) at a FROZEN
support phase phi = 0 (integer radius, Pythagorean direction |v| = t integer) against the
phi-averaged P_edge(lambda).  Monte Carlo over (theta_0, s) uniform on [0,1)^2.

E = 1 iff the first line j (depth j + phi, half-width sqrt(2(j+phi)/lambda) in units of the
lattice spacing t) that holds a lattice point holds at least two.  Points on line j sit at
theta_0 - j s + Z.

Frozen case phi = 0: line 0 has half-width 0, so it is empty unless theta_0 = 0 exactly, which
for integer r happens for the fraction 1/t of the radii (then the tangent line holds exactly one
lattice point, on the circle, and E = 0).  So P_froz(lambda, t) = (1 - 1/t) P0(lambda) with
P0 = P(lambda; phi = 0, theta_0 != 0).

Outputs: table of lambda, P_edge (MC), 1 - lambda/4 (exact for lambda <= 2), P0, and the
integrals  A = int lambda^(-2/3) P_edge dlambda,  B = int lambda^(-2/3) P0 dlambda  over
(0, LMAX] with the tails estimated as c/lambda^2 fits, plus the density of primitive
Pythagorean vectors (count with |v| <= T, compared with 4T/pi + 4).
"""
import numpy as np, json, math, sys
from math import gcd, isqrt

rng = np.random.default_rng(20261225)

def count_points(x, h):
    """#{k in Z : |x + k| < h} for x in [0,1), h >= 0 (open interval)."""
    c = np.ceil(h - x) + np.ceil(h + x) - 1
    return np.maximum(c, 0)

def P_model(lam, phi, nsamp):
    """phi: None -> uniform phi; else fixed value (array of samples all equal)."""
    th0 = rng.random(nsamp)
    s = rng.random(nsamp)
    if phi is None:
        ph = rng.random(nsamp)
    else:
        ph = np.full(nsamp, float(phi))
        if phi == 0.0:
            # theta_0 = 0 exactly is excluded in the frozen case (handled by the 1/t factor)
            th0 = np.where(th0 == 0.0, 0.5, th0)
    E = np.zeros(nsamp, dtype=np.int8)
    done = np.zeros(nsamp, dtype=bool)
    J = int(lam // 8) + 4
    for j in range(J + 1):
        h = np.sqrt(2.0 * (j + ph) / lam)
        x = np.mod(th0 - j * s, 1.0)
        c = count_points(x, h)
        newly = (~done) & (c >= 1)
        E[newly & (c >= 2)] = 1
        done |= newly
        if done.all():
            break
    assert done.all(), "unresolved samples at lambda=%g" % lam
    return E.mean()

def pyth_density(T):
    cnt = 0
    for q in range(-T, T + 1):
        for p in range(-T, T + 1):
            n = q * q + p * p
            if n == 0 or n > T * T or gcd(abs(q), abs(p)) != 1:
                continue
            t = isqrt(n)
            if t * t == n:
                cnt += 1
    return cnt

if __name__ == '__main__':
    nsamp = int(sys.argv[1]) if len(sys.argv) > 1 else 200000
    lams = np.concatenate([np.linspace(0.02, 2.0, 100), np.linspace(2.02, 8.0, 150),
                           np.linspace(8.1, 40.0, 160)])
    rows = []
    for lam in lams:
        pe = P_model(lam, None, nsamp)
        p0 = P_model(lam, 0.0, nsamp)
        rows.append((lam, pe, p0))
    rows = np.array(rows)
    lam, pe, p0 = rows.T
    w = lam ** (-2.0 / 3.0)
    # trapezoid on the three pieces; the piece (0, 0.02] with P ~ 1: int lambda^(-2/3) = 3*0.02^(1/3)
    head = 3 * 0.02 ** (1 / 3)
    A = head + np.trapezoid(w * pe, lam)
    B = head + np.trapezoid(w * p0, lam)
    # tails beyond 40: fit c/lambda^2 on [20, 40] and integrate lambda^(-8/3)
    sel = lam >= 20
    ce = np.mean(pe[sel] * lam[sel] ** 2); c0 = np.mean(p0[sel] * lam[sel] ** 2)
    tail_e = ce * (3 / 5) * 40 ** (-5 / 3); tail_0 = c0 * (3 / 5) * 40 ** (-5 / 3)
    A += tail_e; B += tail_0
    # check 1 - lambda/4 on lambda <= 2
    sel2 = lam <= 2
    dev = np.max(np.abs(pe[sel2] - (1 - lam[sel2] / 4)))
    out = dict(nsamp=nsamp, A_edge=float(A), B_frozen=float(B), diff=float(B - A),
               tail_e=float(tail_e), tail_0=float(tail_0), c_e=float(ce), c_0=float(c0),
               maxdev_1_minus_lam4=float(dev),
               pyth_count_T200=pyth_density(200), four_T_over_pi_plus4=4 * 200 / math.pi + 4,
               pyth_count_T100=pyth_density(100), four_T_over_pi_plus4_100=4 * 100 / math.pi + 4)
    # frozen-direction excess: V_int - V_real ~ (4/(3 pi)) R^(1/3) (B - A) (ignoring the 1/t factor)
    I = 2.712520
    out['rel_excess_coeff'] = float((B - A) / (3 * I))      # (V_int - V_real)/V = coeff * R^(-1/3)
    out['pyth_share_real_coeff'] = float(A / (3 * I))      # V_pyth(real)/V = coeff * R^(-1/3)
    out['pyth_share_int_coeff'] = float(B / (3 * I))       # V_pyth(int)/V  = coeff * R^(-1/3) (before 1/t)
    for R in (10000, 20000):
        out['delta_C_R%d' % R] = float(4 * I / math.pi * (B - A) / (3 * I) * R ** (-1 / 3))
    print(json.dumps(out, indent=1))
    with open('model_frozen.json', 'w') as fh:
        json.dump(out, fh, indent=1)
    with open('model_frozen_table.txt', 'w') as fh:
        fh.write("lambda P_edge 1-lam/4 P0(phi=0)\n")
        for l, a, b in rows:
            fh.write("%.3f %.4f %.4f %.4f\n" % (l, a, 1 - l / 4 if l <= 2 else float('nan'), b))
