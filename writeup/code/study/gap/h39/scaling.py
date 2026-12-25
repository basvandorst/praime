"""Referee check P6: does the exact edge criterion depend on (lam, phi, theta0, s) only?
For each primitive direction (q,p') with x* in the band and lam <= LMAX at Y:
  exact: first non-empty lattice line (quadratic inequality, exact residues) has >= 2 points;
  model: from lam, phi = m0 - G, theta0 = ((a0(m0) - x*)/q) mod 1, s = p'^-1/q: W_j = 2 sqrt(2 (j+phi)/lam),
         theta_j = theta0 + j s, count_j = #{k : |theta_j + k| < W_j/2}; edge iff first j with count >= 1 has count >= 2.
Usage: scaling.py Y [LMAX]"""
import sys, json
from math import isqrt, gcd, sqrt, floor, ceil

def points_on_line(Y, q, pp, m):
    disc = m * m - 4 * q * pp * Y
    if disc <= 0: return 0
    s = isqrt(disc)
    lo = (m - s) // (2 * pp); hi = (m + s) // (2 * pp) + 1
    inv = pow(pp, -1, q) if q > 1 else 0
    a0 = (m * inv) % q
    a = lo + ((a0 - lo) % q); c = 0
    while a <= hi:
        if pp * a * a - m * a + q * Y < 0: c += 1
        a += q
    return c

def model_edge(lam, phi, th0, s, jmax=200):
    for j in range(jmax):
        W = 2 * sqrt(2 * (j + phi) / lam)
        th = (th0 + j * s) % 1.0
        kmin = floor(-W / 2 - th) + 1; kmax = ceil(W / 2 - th) - 1
        cnt = max(0, kmax - kmin + 1)
        if cnt >= 1: return int(cnt >= 2), j
    return 0, jmax

def run(Y, LMAX=6.0):
    A = isqrt(Y); z = int(round(Y ** 0.41))
    nmax = int((LMAX * sqrt(Y) / 2) ** (2 / 3)) + 1
    tot = agree = 0; dis = []; firstline_agree = 0
    for q in range(1, isqrt(nmax) + 1):
        for pp in range(q, nmax // q + 1):
            if gcd(q, pp) != 1: continue
            n = q * pp; xs = sqrt(Y * q / pp)
            if not (z < xs <= A): continue
            lam = 2 * n ** 1.5 / sqrt(Y)
            if lam > LMAX: continue
            g0 = isqrt(4 * n * Y); m0 = g0 + 1
            G = 2 * sqrt(n * Y); phi = m0 - G
            inv = pow(pp, -1, q) if q > 1 else 0
            a0 = (m0 * inv) % q
            th0 = ((a0 - xs) / q) % 1.0; s = inv / q
            # exact
            m = m0; ex = None
            for k in range(200):
                c = points_on_line(Y, q, pp, m)
                if c: ex = (int(c >= 2), k); break
                m += 1
            if ex is None: continue
            mo = model_edge(lam, phi, th0, s)
            tot += 1
            if ex[0] == mo[0]: agree += 1
            else: dis.append((q, pp, round(lam, 3), round(phi, 3), round(th0, 3), ex, mo))
            if ex[1] == mo[1]: firstline_agree += 1
    return dict(Y=Y, LMAX=LMAX, directions=tot, agree=agree, frac=round(agree / tot, 5),
                firstline_agree_frac=round(firstline_agree / tot, 5), examples=dis[:8])

if __name__ == "__main__":
    Y = int(float(sys.argv[1])); L = float(sys.argv[2]) if len(sys.argv) > 2 else 6.0
    print(json.dumps(run(Y, L)))
