# Is the u = 1.2 excess a Möbius-tail artifact of the kernel evaluation?  Recompute K with AMAX = 201 (as used) and 4001, and add the
# explicitly dropped term  T_drop = (pi^2/8)(1/2) Fhat(0) sum_{a<=A} mu(a)/a * (per-pair J-term) which is zero only for A -> infinity.
import sys, math, numpy as np; from sympy import mobius
src = open('zkernel_theory.py').read(); body = src[src.index('# ---- F and its Fourier transform'):src.index('AMAX = 201')]
ns = {'sys': sys, 'math': math, 'np': np, 'mobius': mobius, 'MEXP': 4}; exec(body, ns); K1 = ns['K1']; F0 = ns['F0']; FH0 = float(ns['FH'][0]); JG = ns['JG']
def Kbuild(AMAX):
    MU = [(a, int(mobius(a))) for a in range(1, AMAX + 1, 2) if mobius(a) != 0]
    KG = np.zeros_like(JG)
    for a, mu in MU: KG += mu / a**2 * K1(a * JG)
    KG *= math.pi**2 / 8; mert = sum(mu / a for a, mu in MU)
    return (lambda J: np.interp(np.log(np.atleast_1d(J).astype(float)), np.log(JG), KG, left=KG[0], right=1.0)), mert
def primes1(X):
    s = np.ones(X + 1, dtype=bool); s[:2] = False
    for i in range(2, int(X**0.5) + 1):
        if s[i]: s[i*i::i] = False
    p = np.nonzero(s)[0]; return p[p % 4 == 1].astype(float)
exact = {397: {1.2: .620, 1.3: .560, 1.4: .478}, 1997: {1.2: .719, 1.3: .659, 1.4: .564}, 9973: {1.2: .779, 1.3: .733, 1.4: .644}}
for AMAX in (201, 1001, 4001):
    K, mert = Kbuild(AMAX)
    print('AMAX = %d: sum_{a odd sqfree <= AMAX} mu(a)/a = %+.5f' % (AMAX, mert))
    for P0, tab in exact.items():
        Q = primes1(P0); N = len(Q); P = Q[-1]; w = Q**-0.5; W2 = w.sum()**2 - (w * w).sum(); ww = np.outer(w, w); np.fill_diagonal(ww, 0.0)
        row = []
        for u, ex in sorted(tab.items()):
            M = P**u; JD = np.sqrt(np.outer(Q, Q) / M)
            k = (ww * K(JD.ravel()).reshape(N, N)).sum() / W2
            # dropped J-term, kernel units: per pair (1/2) J Fhat(0) * (X/sqrt D) summed with mu(a)/a, normalised like the kernel: (pi^2/8)*(Fhat(0)/F0)*... -> in K1 units it is -(1/2)*(2 J Fhat(0)/F0)*(pi^2/8)*sum mu/a ... we compute the exact expression:
            drop = (math.pi**2 / 8) * mert * (ww * (JD * FH0 / F0)).sum() / W2
            row.append('u=%.1f: K %.3f (exact %.3f, diff %+.3f), dropped Mertens term %+.3f' % (u, k, ex, k - ex, drop))
        print('   P = %d: ' % P + ' | '.join(row), flush=True)
