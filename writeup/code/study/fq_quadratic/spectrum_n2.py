"""Spectrum of the degree-2 Legendre graph L_ij = (f_i/f_j) over irreducible monic quadratics (q = 13, 17, 29, 37).
If L is a GL_2(F_q)-invariant operator on the finite upper half plane H_q (|H| = q(q-1)/2 after identifying z ~ zbar), its eigenvalue multiplicities
are dimensions of irreducible constituents of the permutation representation of PGL_2(F_q) on H: 1, q, q+1 (principal series), q-1 (discrete series).
Prints: distinct eigenvalues (rounded), multiplicities, the row sum (trivial eigenvalue), max |lambda| versus 2 sqrt(q) and q, and sum lambda^3 / 6 = T3 check.
Also the 'distance' structure: number of distinct values of Res(f,g) mod squares... we check how many distinct (f/g)-patterns the stabiliser orbits give:
count of distinct values of d(z,w) = N(z-w)/(Im z Im w) over pairs, and that (f/g) is a function of d alone (prediction: chi(d(d-4 delta))).
"""
import sys, numpy as np
from collections import Counter
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
from fqvar import irreducibles, jacobi, chi2
for q in [13, 17, 29, 37]:
    P = list(irreducibles(2, q)); I = len(P)
    L = np.zeros((I, I));
    for i in range(I):
        for j in range(i + 1, I): L[i, j] = L[j, i] = jacobi(P[i], P[j], q)
    ev = np.linalg.eigvalsh(L); evr = np.round(ev, 6)
    mult = Counter(evr)
    print('q=%d I=%d: row sum (trivial eigenvalue) = %.0f; max|lambda| = %.3f, 2sqrt(q) = %.3f, q = %d; sum lambda^3/6 = %.0f' %
          (q, I, L.sum(axis=1)[0], np.abs(ev).max(), 2 * q**0.5, q, (ev**3).sum() / 6), flush=True)
    ms = sorted(mult.items(), key=lambda t: -t[1])
    print('   multiplicities (eigenvalue: mult):', ', '.join('%.3f:%d' % (e, m) for e, m in ms[:12]), '... distinct eigenvalues: %d' % len(mult), flush=True)
    print('   multiplicity histogram:', sorted(Counter(mult.values()).items()), flush=True)
    # distance structure: f = t^2 + b t + c <-> root z = (-b + sqrt(b^2-4c))/2; take delta = a fixed non-square; write z = x + y sqrt(delta)
    delta = next(d for d in range(2, q) if chi2(d, q) == -1)
    inv2 = pow(2, q - 2, q)
    def xy(f):
        c, b, _ = f                      # ascending coefficients: c + b t + t^2
        disc = (b * b - 4 * c) % q       # = 4 delta y^2 for some y:  z = -b/2 + y sqrt(delta), y^2 = disc / (4 delta)
        y2 = disc * pow(4 * delta % q, q - 2, q) % q
        y = next(v for v in range(1, q) if v * v % q == y2)
        return (-b * inv2) % q, y
    pts = [xy(f) for f in P]
    def dist(p1, p2):
        (x1, y1), (x2, y2) = p1, p2
        return ((x1 - x2) ** 2 - delta * (y1 - y2) ** 2) % q * pow(y1 * y2 % q, q - 2, q) % q
    patt = {}
    ok = True
    for i in range(I):
        for j in range(i + 1, I):
            d = dist(pts[i], pts[j]); d2 = dist(pts[i], (pts[j][0], (-pts[j][1]) % q))   # distance to the conjugate point
            key = frozenset([d, d2])
            s = int(L[i, j])
            if key in patt and patt[key] != s: ok = False
            patt[key] = s
    pred_ok = all(s == chi2(d * (d - 4 * delta) % q, q) for key, s in patt.items() for d in key if d * (d - 4 * delta) % q)
    print('   (f/g) is a function of the distance pair {d(z,w), d(z,wbar)}: %s; number of classes: %d; matches chi(d(d - 4 delta)) on all classes with d(d-4delta) != 0: %s' % (ok, len(patt), pred_ok), flush=True)
