#!/usr/bin/env python3
"""h152: exact-resonance covariances. For x = r t, x' = s t (coprime r, s) the vertex indicators L_x(Y), L_x'(Y) are
coupled through Y mod t^2; prediction (derived in PROOF.md, section 4):
   Cov(L_x, L_x') ~ (1/(r s)) Var_a[ Ftilde((1 - a) t / Y^(1/3)) ],  a uniform,
with Ftilde(u) = P(mtilde >= u), mtilde = m / gamma^(1/3), int Ftilde = c' = 0.6925, int Ftilde^2 = kappa = 0.52.
For coprime x, x' the covariance over a long block should be ~ 0 (non-resonant, geometric-sum saving).
L_x(Y) is evaluated by the exact formula Phi = 1[1 - {Y/x} <= min_k (k^2 gamma + ||k {Y/x^2}||)] (Theorem 1 of h139,
Lemma 1 of h133), gamma = Y / x^3, over Y in [Y0, Y0 + Lam).  Usage: resonance.py [Y0] [Lam]"""
import sys, json, math, time
import numpy as np
from fractions import Fraction

def L_formula(Y, x):
    """vectorised exact vertex indicator (model) for integer array Y and fixed x"""
    Yf = Y.astype(np.float64)
    alpha = (Y % x) / x
    beta = (Y % (x * x)) / (x * x)
    gamma = Yf / float(x) ** 3
    R = 2 / np.sqrt(gamma.max()); W = int(1.5 * R + 3)
    m = np.full(len(Y), np.inf)
    for k in range(1, W + 1):
        kb = k * beta; d = np.abs(kb - np.rint(kb))
        m = np.minimum(m, k * k * gamma + d)
    return ((1 - alpha) <= m).astype(np.float32), gamma

def Ftilde_table(gamma, G=1 << 15):
    R = 2 / math.sqrt(gamma); W = int(1.5 * R + 3)
    b = (np.arange(G) + 0.5) / G
    m = np.full(G, np.inf)
    for k in range(1, W + 1):
        kb = k * b; m = np.minimum(m, k * k * gamma + np.abs(kb - np.rint(kb)))
    return np.sort(m / gamma ** (1 / 3))

def predicted_cov(r, s, t, Y13, ms):
    """(1/(rs)) Var_a Ftilde((1-a) t / Y13) with a uniform on [0,1): numeric integral"""
    u = np.linspace(0, 1, 200001)[:-1]            # u = 1 - a
    F = 1.0 - np.searchsorted(ms, u * t / Y13, side='left') / len(ms)
    return float((F ** 2).mean() - F.mean() ** 2) / (r * s), float(F.mean())

def main():
    Y0 = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**8
    Lam = int(float(sys.argv[2])) if len(sys.argv) > 2 else 12_000_000
    Y = np.arange(Y0, Y0 + Lam, dtype=np.int64)
    Y13 = (Y0 + Lam / 2) ** (1 / 3)
    pairs = [  # (x, x', label)
        (2000, 6000, 'resonant t=2000 (r,s)=(1,3)'),
        (2000, 3000, 'resonant t=1000 (2,3)'),
        (2500, 3500, 'resonant t=500 (5,7)'),
        (3000, 4500, 'resonant t=1500 (2,3)'),
        (4000, 6000, 'resonant t=2000 (2,3)'),
        (6000, 9000, 'resonant t=3000 (2,3)'),
        (2000, 6001, 'coprime (2000, 6001)'),
        (2001, 3001, 'coprime (2001, 3001)'),
        (2500, 3501, 'coprime (2500, 3501)'),
        (4001, 6001, 'coprime (4001, 6001)'),
        (3000, 3001, 'neighbours (3000, 3001)'),
        (3000, 3002, 'neighbours (3000, 3002)'),
    ]
    cache = {}
    out = []
    t0 = time.time()
    for x, xp, lab in pairs:
        L1, g = L_formula(Y, x); g1 = float(g.mean()); del g
        L2, g = L_formula(Y, xp); g2 = float(g.mean()); del g
        L1 = L1.astype(np.float64); L2 = L2.astype(np.float64); cov = float(np.mean(L1 * L2) - L1.mean() * L2.mean())
        corr = cov / math.sqrt(L1.var() * L2.var())
        d = dict(x=x, xp=xp, label=lab, meanL=[float(L1.mean()), float(L2.mean())],
                 rho_law=[0.692543 * Y13 / x, 0.692543 * Y13 / xp], cov=cov, corr=corr)
        g = math.gcd(x, xp); t = g; r, s = x // g, xp // g
        if g > 1:
            ms = Ftilde_table(g1)
            pc, Fm = predicted_cov(r, s, t, Y13, ms)
            d.update(t=t, r=r, s=s, cov_pred=pc, corr_pred=pc / math.sqrt(L1.var() * L2.var()), check_meanF=Fm * Y13 / t)
        out.append(d)
        print("%-32s cov=%+.5f corr=%+.4f" % (lab, cov, corr) + ("  pred cov=%+.5f corr=%+.4f" % (d['cov_pred'], d['corr_pred']) if g > 1 else ""))
    print("means L vs law:", [(d['x'], round(d['meanL'][0], 4), round(d['rho_law'][0], 4)) for d in out[:6]])
    print("seconds", time.time() - t0)
    json.dump(dict(Y0=Y0, Lam=Lam, pairs=out), open('/tmp/claude-1000/s/369893850648/scratchpad/gapH152/resonance_%d.json' % Y0, 'w'), indent=1)

if __name__ == '__main__':
    main()
