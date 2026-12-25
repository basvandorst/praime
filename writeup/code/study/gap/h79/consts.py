from fractions import Fraction
from mpmath import mp, mpf, zeta, pi, quad, sqrt, log, inf
import math, numpy as np
mp.dps = 30
# s_31
s31 = Fraction(1)
for q in [2,3,5,7,11,13,17,19,23,29,31]: s31 *= Fraction(q-1, q)
print("s_31 =", s31, float(s31), "1/s_31 =", 1/float(s31))
# F(h)
def sqfree_mask(S):
    m = np.ones(S+1, dtype=bool); m[0] = False
    for q in range(2, math.isqrt(S)+1): m[q*q::q*q] = False
    return m
S = 2_000_000; mask = sqfree_mask(S); s = np.arange(S+1, dtype=np.float64); s[0] = 1
def F(h):
    v = np.minimum(1.0, h/s**2) * s**(-2.0/3.0); v[0] = 0
    main = float(np.sum(v[mask]))
    tail = (6/math.pi**2) * h * (3/5) * S**(-5/3)   # sum_{s>S} sqfree h s^{-8/3}
    return main + tail
A = (6/math.pi**2)*(18/5); Bc = float(zeta(mpf(2)/3)/zeta(mpf(4)/3))
print("A =", A, "zeta(2/3) =", zeta(mpf(2)/3), "zeta(4/3) =", zeta(mpf(4)/3), "ratio =", Bc)
for h in [6.5, 10, 20, 100, 1000]:
    f = F(h); asym = A*h**(1/6) + Bc
    print(f"h={h}: F={f:.6f} asym={asym:.6f} rel={(asym/f-1)*100:.3f}%")
# ln(A/z) in the program band
for N in [1e12, 1e14, 1e16, 2e9]:
    z = 2*int(round((2*N)**(1/3)))+1; print(f"N={N:.0e}: ln(A/z) code = {math.log(math.sqrt(N)/z):.3f}, theory N^0.09: {0.09*math.log(N):.3f}")
# Lemma 3.3: recompute both pieces directly from the (lambda, phi) model
def E_lp(l, p):   # E[(N_first-1)^+] at (lambda, phi), via (a),(d) of h73
    W0 = 2*sqrt(2*p/l); W1 = 2*sqrt(2*(1+p)/l)
    if p >= l/8: return W0 - 1
    return (1 - W0)*(W1 - 1)
def P_lp(l, p):
    W0 = 2*sqrt(2*p/l); W1 = 2*sqrt(2*(1+p)/l)
    if p >= l/8: return min(W0 - 1, 1)
    return (1 - W0)*min(W1 - 1, 1)
def inner(f, l):
    # kinks in phi: phi = l/8 (W0=1), W0 = 2 -> phi = l/2, W1 = 2 -> phi = l/2 - 1
    pts = sorted(set([mpf(0), mpf(1)] + [x for x in [l/8, l/2, l/2 - 1] if 0 < x < 1]))
    return quad(lambda p: f(l, p), pts)
def outer(f):
    # substitute l = u^6 to kill the endpoint singularity; kinks at l = 2, 8/3, 4
    g = lambda u: 6*u**5 * u**(-2) * inner(f, u**6)
    pts = [mpf(0)] + [mpf(x)**(mpf(1)/6) for x in [2, mpf(8)/3, 4, 8]]
    return quad(g, pts)
AE = outer(E_lp); BP = outer(P_lp)
print("int_0^8 l^-1/3 E   =", AE)
print("int_0^8 l^-1/3 Pedge =", BP)
print("Delta =", AE - BP, " (manuscript 8.64515335534330)")
G = lambda mu: quad(lambda t: (1 - sqrt(t))*(sqrt(t+mu) - 1), [0, 1])
piece = mpf(8)**(mpf(2)/3) * quad(lambda mu: mu**(-mpf(8)/3)*G(mu), [1, inf])
print("10.8 + G-piece =", mpf('10.8') + piece, " G-piece =", piece)
print("[0,2] exact:", mpf(3)/2*mpf(2)**(mpf(2)/3) - mpf(3)/20*mpf(2)**(mpf(5)/3))
I = mpf('2.712520'); IB = I + (AE - BP)
print("I_B =", IB, "C_B =", 2*IB/pi**2, "c'_B =", 2**(mpf(1)/3)*2*IB/pi**2, "B/V =", IB/I)
print("c' =", 2**(mpf(1)/3)*2*I/pi**2)
