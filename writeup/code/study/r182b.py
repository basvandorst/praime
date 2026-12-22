"""Round 182, follow-up named in the registration: the entropy of the order-2 conditioned gap law (round 47 / round 177's
loop restriction) on the loop's grid, the comparator round 57 used for the primes, against the measured entropies
stored by r182.py. The registered discrete leading-order comparator has E[g] = 1.10 lambda at lambda = 21 (its mean gap is
not lambda) and sits 0.10 bits above the asymptote while the data sit below it; the conditioned law has the right
density by construction. usage: R182_Q=3 R182_L0=1e9 R182_L1=1.1e9 R182_IN=r182_q3_1e9.json python3 r182b.py"""
import os, json, math, time
from itertools import combinations
import numpy as np
import r47

OUT = r47.OUT; PP = r47.PP
Q = int(os.environ.get('R182_Q', 3))
L0 = int(float(os.environ.get('R182_L0', 1e9))); L1 = int(float(os.environ.get('R182_L1', 1.1e9)))
IN = os.path.join(OUT, os.environ.get('R182_IN', 'r182_q%d_1e9.json' % Q))
CLASSES = [a for a in range(Q) if math.gcd(a, Q) == 1] if Q > 1 else [0]
PHI = len(CLASSES); STEP = 2 if Q == 1 else (Q if Q % 2 == 0 else 2 * Q)
CLS_ALL = np.array([a for a in range(PP) if math.gcd(a, PP) == 1], dtype=np.int64)
GMULT = float(os.environ.get('R182_GMULT', 24))


def law_weight(h, rho0):
    """order-2 conditioned weight of the gap h on the grid of multiples of STEP (interior = grid points), averaged over the classes"""
    pts = np.arange(STEP, h, STEP, dtype=np.int64); n = len(pts)
    S2 = float(r47.S_gt(np.array([[0, h]]))[0])
    cls = CLS_ALL[np.gcd(CLS_ALL + h, PP) == 1]
    if n == 0:
        return rho0 * S2 * len(cls) / len(CLS_ALL)
    s1 = r47.S_gt(np.stack([np.zeros(n, np.int64), np.full(n, h), pts], 1)) / S2
    M = (np.gcd(cls[:, None] + pts[None, :], PP) == 1).astype(np.float64)
    p = rho0 * s1; L = M @ np.log1p(-p)
    if n > 1:
        ij = np.array(list(combinations(range(n), 2)), dtype=np.int64)
        s2 = r47.S_gt(np.stack([np.zeros(len(ij), np.int64), np.full(len(ij), h), pts[ij[:, 0]], pts[ij[:, 1]]], 1)) / S2
        R = np.zeros((n, n)); rij = s2 / (s1[ij[:, 0]] * s1[ij[:, 1]]) - 1
        R[ij[:, 0], ij[:, 1]] = rij; R[ij[:, 1], ij[:, 0]] = rij
        w = p / (1 - p); L = L + 0.5 * np.sum((M @ ((w[:, None] * w[None, :]) * R)) * M, axis=1)
    return rho0 * S2 * float(np.sum(np.exp(L))) / len(CLS_ALL)


if __name__ == '__main__':
    t0 = time.time()
    d = json.load(open(IN)); lam = d['lambda']; rho0 = 1 / (lam * r47.RHO_DEN)
    G = int(GMULT * PHI * lam) // STEP * STEP
    Ds = np.arange(STEP, G + 1, STEP); w = np.array([law_weight(int(h), rho0) for h in Ds])
    mass = w.sum(); p = w / mass; H = float(-np.sum(p * np.log2(p))); mean_gap = float(np.sum(p * Ds))
    print('q = %d, lambda %.4f: order-2 law to G = %d, mass %.5f, mean gap / (phi lambda) %.4f, H = %.5f bits (asymptote %.5f, discrete %.5f); %d s' %
          (Q, lam, G, mass, mean_gap / (PHI * lam), H, d['H_asymptote'], d['H_law_discrete'], time.time() - t0))
    d['H_law_order2'] = H; d['order2_mass'] = mass; d['order2_G'] = G; d['order2_mean_gap_over_phi_lambda'] = mean_gap / (PHI * lam)
    for a in CLASSES:
        r = d['per_class'][str(a)]; r['data_minus_order2'] = r['H_data'] - H
        print('   class %2d: H data %.5f, data - order-2 law %+.5f' % (a, r['H_data'], r['data_minus_order2']))
    json.dump(d, open(IN, 'w'), indent=1)
