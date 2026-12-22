# Independent reproduction of numbers in the Rubinstein et al. zeta paper:
# G(x) at 1e4..2e6 (I.1), and the q=11, d=1319 table: P, M, excess per translate (II.14-II.17, II.26)
import numpy as np, mpmath as mp
from sympy import primerange
mp.mp.dps = 20
gamma = float(mp.euler)

def primes_upto(N):
    s = np.ones(N+1, dtype=bool); s[:2] = False
    for i in range(2, int(N**0.5)+1):
        if s[i]: s[i*i::i] = False
    return np.nonzero(s)[0]

# ---- G(x) = sum_{n<=x} Lambda(n)(x/n-1) - x log x + (1+gamma) x
P = primes_upto(2_000_000)
logP = np.log(P.astype(float))
def G(x):
    tot = 0.0
    for p, lp in zip(P, logP):
        if p > x: break
        ph = p
        while ph <= x:
            tot += lp*(x/ph - 1.0); ph *= p
    return tot - x*np.log(x) + (1+gamma)*x
for x in (1e4, 1e5, 1e6, 2e6):
    print("G(%g) = %.3f" % (x, G(x)))
print("log 2pi =", float(mp.log(2*mp.pi)))

# ---- table q=11, d=1319, N=16, n=4 ; x=1000, b=10, a=10000
q, d, N = 11, 1319, 16
def leg(r, m):
    r %= m
    if r == 0: return 0
    return 1 if pow(r, (m-1)//2, m) == 1 else -1
cols = {1:0, 3:1, 5:2, 7:3}
def col(r):
    r %= N
    return cols[min(r, N-r)]
a = 10000.0
def weights(u):  # u in {1,3,5,7}: distinguished cell (1, [u]) gets weight 10, others 0.05
    w = np.full((2,4), 0.05); w[1, cols[u]] = 10.0; return w
Pbig = primes_upto(200000)
cells = []  # (row, col, coef, r)
for p in Pbig.tolist():
    if p in (2, q): continue
    ph = p
    while ph <= 200000:
        c = (1 - leg(ph, d))*np.log(p)
        if c != 0:
            cells.append(((1+leg(ph, q))//2, col(ph), c, ph))
        ph *= p
cells = np.array(cells, dtype=float)
def Pu(u):
    w = weights(u)
    wi = w[cells[:,0].astype(int), cells[:,1].astype(int)]
    return np.sum(cells[:,2]*np.maximum(a/cells[:,3] - wi, 0.0))
# c_chi = L'/L(1,chi) for chi = Legendre mod m, via Hurwitz zeta: L(s)=m^-s sum chi(a) zeta(s,a/m)
def cchi(m):
    # L(1,chi) = -(1/m) sum chi(a) psi(a/m);  L'(1,chi) = -log(m) L(1,chi) - (1/m) sum chi(a) gamma_1(a/m)
    L  = -sum(leg(aa, m)*mp.digamma(mp.mpf(aa)/m) for aa in range(1, m))/m
    L1 = -mp.log(m)*L - sum(leg(aa, m)*mp.stieltjes(1, mp.mpf(aa)/m) for aa in range(1, m))/m
    return float(L1/L)
c_d = cchi(d); c_q = cchi(q)
print("c_chi11 = %.6f  c_chi1319 = %.12f" % (c_q, c_d))
logw_mean = (np.log(10) + 7*np.log(0.05))/8
M = a*(np.log(a) - 1 - gamma + c_d - logw_mean)
print("M = %.4f" % M)
for u in (1,3,5,7):
    pu = Pu(u); print("u=[%d]  P=%.4f  P-M=%.4f" % (u, pu, pu-M))
print("mean excess = %.4f" % (np.mean([Pu(u) for u in (1,3,5,7)]) - M))
