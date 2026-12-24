# Exact dual decomposition of the class-even quadruple sum of type 31 at X = 200 (P = 1999, u = 1.6) by dual frequency l:
#   (Q31(c1) + Q31(c3))/2 = sum_quad D^{-1/2} sum_l psi_D(l) c^e_l(J_D),  psi_D = Kronecker (D/.) (zero for even l), c^e_l(J) = (pi^2/(4F0)) sum_{a odd sqfree <= AMAX} mu(a)/a^2 Phihat(l/(4 a^2 J^2)).
# Stores G(l) = sum_quad D^{-1/2} psi_D(l) c^e_l(J_D) for all l (quad_ell_G.npy) and prints the split: squares / by number of prime factors of the squarefree part / by size.
# Exact targets (quad_X): Q31(c1) = 9.8, Q31(c3) = 7.2 -> even 8.5; det (quad_det_X, type 31, X=200) even +1.0.
import sys, math, itertools, numpy as np; from sympy import primerange, mobius
X = 200; P0 = 2000; u = 1.6; AMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 7
Q = np.array(list(primerange(3, P0 + 1)), float); P = Q[-1]; M = P ** u; Qx = Q[Q <= X]; A = Qx[Qx % 4 == 1]; B = Qx[Qx % 4 == 3]
F0 = 3 * math.sqrt(2 * math.pi)
def Phihat(y):
    z = 2 * math.pi * np.asarray(y, float); return math.sqrt(2 * math.pi) * np.exp(-z * z / 2) * (z**4 - 6 * z * z + 3)
MU = [(a, int(mobius(a))) for a in range(1, AMAX + 1, 2) if mobius(a) != 0]
quads = np.array([(a1, a2, a3, b) for (a1, a2, a3) in itertools.combinations(A, 3) for b in B]); D = quads.prod(axis=1); J = np.sqrt(D / M)
LMAX = int(4 * J.max()**2 * AMAX**2 * 1.3) + 1; print('quadruples %d, J in [%.2f, %.1f], LMAX = %d, AMAX = %d' % (len(quads), J.min(), J.max(), LMAX, AMAX), flush=True)
L = np.arange(1, LMAX + 1, dtype=np.int64)
# squarefree kernel structure: omega(sqfree part) and square flag
omega = np.zeros(LMAX + 1, dtype=np.int8); rem = np.arange(LMAX + 1, dtype=np.int64)
for p in range(2, int(LMAX**0.5) + 1):
    if rem[p] != p and omega[p] != 0: continue   # composite already processed? use simple sieve: process primes only
    if any(p % q == 0 for q in (2, 3, 5, 7, 11, 13) if q < p): continue
    pp = p * p
    while pp <= LMAX:
        rem[pp::pp] //= (p * p)  # not exact for higher powers; handled by repeating
        pp *= p * p
    pass
# simpler exact approach: compute squarefree part s(l) by dividing out p^2 repeatedly, then omega(s) by sieve
s_part = np.arange(LMAX + 1, dtype=np.int64)
for p in range(2, int(LMAX**0.5) + 1):
    if all(p % q for q in range(2, int(p**0.5) + 1)):
        p2 = p * p
        for _ in range(3):
            idx = np.arange(0, LMAX + 1, p2); m = s_part[idx] % p2 == 0; s_part[idx[m]] //= p2
om = np.zeros(LMAX + 1, dtype=np.int8)
for p in range(2, LMAX + 1):
    pass
# omega of s via sieve over primes up to LMAX is too slow in Python; instead count prime factors of s_part by a numpy sieve on s_part values <= LMAX
cnt = np.zeros(LMAX + 1, dtype=np.int8)
sieve = np.ones(LMAX + 1, dtype=bool); sieve[:2] = False
for p in range(2, int(LMAX**0.5) + 1):
    if sieve[p]: sieve[p*p::p] = False
primes_all = np.nonzero(sieve)[0]
for p in primes_all:
    cnt[p::p] += 1
om = cnt[s_part]   # omega(squarefree part)
issq = s_part == 1
G = np.zeros(LMAX + 1)
tabs = {int(p): (-np.ones(int(p), dtype=np.int8)) for p in Qx}
for p, t in tabs.items(): t[0] = 0; t[(np.arange(1, p) ** 2) % p] = 1
odd = (L % 2 == 1); sgn3 = np.where((L % 4 == 3), -1.0, 1.0)
for qi in range(len(quads)):
    q = quads[qi]; Dq = D[qi]; Jq = J[qi]; LM = int(4 * Jq**2 * AMAX**2 * 1.3) + 1; l = L[:LM]
    c = np.zeros(LM)
    for a, mu in MU: c += mu / a**2 * Phihat(l / (4 * a * a * Jq * Jq))
    c *= math.pi**2 / (4 * F0)
    psi = odd[:LM].astype(float)
    for r in q:
        r = int(r); v = tabs[r][l % r].astype(float)
        if r % 4 == 3: v = v * sgn3[:LM]
        psi *= v
    G[1:LM + 1] += psi * c / math.sqrt(Dq)
    if qi % 4000 == 0: print('  %d / %d quadruples' % (qi, len(quads)), flush=True)
np.save('quad_ell_G.npy', G)
tot = G.sum(); print('total even dual sum %+.3f (exact even 8.5; det even +1.0)' % tot)
print('squares: %+.3f' % G[issq].sum())
for w in range(1, 6): print('omega(sqfree part) = %d: %+.3f  (number of such l: %d)' % (w, G[om == w].sum(), (om == w).sum()))
cum = np.cumsum(G)
for Lc in (10, 100, 1000, 10**4, 10**5, 10**6, LMAX): print('cumulative to l <= %d: %+.3f' % (Lc, cum[min(Lc, LMAX)]))
