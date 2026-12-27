"""Derived law: along a rotation by beta, Cov(psi(t),psi(t+h beta))/Var = 6{h beta}^2-6{h beta}+1
(Fourier: psi(t) = -sum sin(2pi m t)/(pi m), sum cos(2pi m u)/m^2 = pi^2 B_2({u})).
In the band x in (X,2X], beta = Y/x^2 has density (1/2) beta^{-3/2} on [1/4,1), giving E[r(1)] = -1/4."""
import sys, math, numpy as np
from fractions import Fraction as Fr
sys.path.insert(0, "/home/bas/praime/writeup/code/study/gap/h294")
from runlib import block

# (1) exact integrals: E[beta]=1/2, E[beta^2]=7/24, E[r(1)] = 6*7/24 - 6*1/2 + 1 = -1/4
Eb, Eb2 = Fr(1,2), Fr(7,24)
print("exact: E[beta]=%s  E[beta^2]=%s  E[r(1)]=6E[b^2]-6E[b]+1 = %s"
      % (Eb, Eb2, 6*Eb2 - 6*Eb + 1))

# (2) the Fourier identity itself, numerically to high order
def r_formula(u):
    f = u - np.floor(u)
    return 6*f*f - 6*f + 1
def r_fourier(u, M=200000):
    m = np.arange(1, M+1)
    return (6/math.pi**2) * np.sum(np.cos(2*math.pi*m*u)/m**2)
err = max(abs(r_fourier(u) - r_formula(np.array(u))) for u in (0.1, 0.3, 0.5, 0.7, 0.9))
print("identity 6B_2({u})*? vs Fourier sum, max abs err over 5 u: %.2e" % err)

# (3) empirical: measured acf of psi_x vs the law evaluated on the block's own betas
def acf(v, h):
    a, b = v[:-h] - v.mean(), v[h:] - v.mean()
    return float((a*b).mean()/v.var())
rng = np.random.default_rng(294)
print("\n  h |  measured r(h)        |  law E[6{h b}^2-6{h b}+1]  (mean over block betas)")
for exp in (9, 10):
    base = 10**exp
    Ys = [int(base + rng.integers(1, base//8)) for _ in range(6)]
    M = np.zeros(10); P = np.zeros(10)
    for Y in Ys:
        d = block(Y); psi = d['psi']; be = d['beta']
        for h in range(1, 11):
            M[h-1] += acf(psi, h)/len(Ys)
            P[h-1] += float(r_formula(h*be).mean())/len(Ys)
    print("  exp=%d" % exp)
    for h in range(1, 11):
        print("  %2d |  %+.4f              |  %+.4f" % (h, M[h-1], P[h-1]))
