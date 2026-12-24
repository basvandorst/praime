# Explicit-formula convention check on a few moduli: prime side A = sum_n Lambda(n) chi(n) n^{-1/2} G(log n) vs zero side.
import numpy as np, math, cypari2
from scipy.special import digamma
from sympy import primerange, jacobi_symbol
pari = cypari2.Pari(); pari.allocatemem(300_000_000)
M = 21161; Pbar = 11623.0; L0 = math.log(Pbar); sig = 0.25
def G(x):  # weight so that Lambda(p)/sqrt(p) * G(log p) = W(p) = exp(-(log p-L0)^2/2sig^2)
    return np.exp(-(x - L0)**2/(2*sig**2)) * np.exp(x/2) / x
xs = np.linspace(L0 - 8*sig, L0 + 8*sig, 4001); dx = xs[1]-xs[0]; Gx = G(xs)
def h(t):  # h(t) = int G(x) cos(t x) dx  (real, even), chunked
    t = np.atleast_1d(t); out = np.empty(len(t))
    for i in range(0, len(t), 500): out[i:i+500] = (Gx[None,:] * np.cos(np.outer(t[i:i+500], xs))).sum(1) * dx
    return out
ts = np.linspace(-80, 80, 16001); dt = ts[1]-ts[0]; ht = h(ts)
def arch(q, a):
    rho = (np.log(q/np.pi) + np.real(digamma(0.25 + a/2 + 1j*ts/2))) / (2*np.pi)
    return (ht * rho).sum() * dt
# prime side over all n <= 3e6 (prime powers too)
N = 3_000_000
primes = np.array(list(primerange(2, N)))
def prime_side(D):
    tot = 0.0
    for k in range(1, 18):
        pk = primes[primes**k < N] if k > 1 else primes
        n = pk.astype(float)**k
        x = np.log(n); w = (np.abs(x - L0) < 8*sig)
        if not w.any(): continue
        pk = pk[w]; n = n[w]; x = x[w]
        chi = np.array([int(pari('kronecker(%d,%d)' % (D, int(p)))) for p in pk], dtype=float)**k
        tot += (np.log(pk.astype(float)) * chi / np.sqrt(n) * G(x)).sum()
    return tot
for m in (12037, 25013, 50021):
    D = m if m % 4 == 1 else -m
    for (Dq, q, a) in ((D, abs(D), 0 if D > 0 else 1), (-4*D, 4*abs(D), 0 if -4*D > 0 else 1)):
        z = np.array([float(x) for x in pari('lfunzeros(lfuncreate(%d), 40)' % Dq)])
        zs = np.sum(h(z)) * 2  # zeros come in +-gamma pairs; lfunzeros gives gamma > 0 only? check
        print('D=%d q=%d a=%d  #zeros<40: %d  sum_h(+gamma)*2 = %.4f  arch = %.4f  prime side = %.4f  h(0)=%.4f' % (Dq, q, a, len(z), zs, arch(q, a), prime_side(Dq), h(0.0)[0]), flush=True)
