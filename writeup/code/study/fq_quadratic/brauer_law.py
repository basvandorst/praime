"""Proof of the decomposition law of (s_n - s_1)^2 into Sp(4) local systems (Results J, K) via Brauer's formula.
Weights of Sp(4): Z^2 with Weyl group W = {signed permutations}, rho = (2, 1).  For any weight mu, A_{mu+rho}/A_rho is the straightened
character: 0 if mu + rho has a zero coordinate or equal |coordinates|, else sgn(w) chi_{w(mu+rho) - rho} with w(mu+rho) dominant.
Brauer: the orbit sum m_lambda = sum_{mu in W.lambda} A_{mu+rho}/A_rho.  Un-normalised Frobenius traces: eigenvalues alpha_1, q/alpha_1,
alpha_2, q/alpha_2; x_i = alpha_i/sqrt q.  A monomial of weight mu has trace q^{(mu_1+mu_2)/2} x^mu ... so a symmetric Laurent polynomial
sum_mu c_mu x^mu of total 'q-degree' D (each monomial alpha_1^{e1} alpha_2^{e2}... carries q^{(D - mu_1 - mu_2)/2} after substituting
alpha_2 -> q/alpha_2 etc.).  Here we simply expand (s_n - s_1)^2 in the alphas, write each monomial alpha_1^{i} alpha_2^{j} as
q^{(i+j - |i| - |j|)/2}... : we reduce every monomial to x1^{i} x2^{j} q^{(2n - i - j)/2} with the x-exponents the WEIGHTS (i, j in Z),
then apply Brauer to each W-orbit.  Output: the coefficients c_{a,b}(q); compared with decomp_law for n = 7, 11, 13 and stated for general n.
"""
import sys, sympy as sp
from itertools import permutations, product
q = sp.Symbol('q')
W = []
for perm in permutations([0, 1]):
    for signs in product([1, -1], repeat=2):
        W.append((perm, signs))
def act(w, v):
    perm, signs = w; return tuple(signs[i] * v[perm[i]] for i in range(2))
def sgn(w):
    perm, signs = w; s = 1 if perm == (0, 1) else -1
    return s * signs[0] * signs[1]
rho = (2, 1)
def straighten(mu):
    """A_{mu+rho}/A_rho as (sign, dominant weight) or None."""
    v = (mu[0] + rho[0], mu[1] + rho[1])
    if v[0] == 0 or v[1] == 0 or abs(v[0]) == abs(v[1]): return None
    for w in W:
        u = act(w, v)
        if u[0] > u[1] > 0: return (sgn(w), (u[0] - rho[0], u[1] - rho[1]))
    raise RuntimeError
def decompose(n):
    """(s_n - s_1)^2 with s_k = x1^k + x1^-k + x2^k + x2^-k (normalised eigenvalues) -> dict (a,b) -> coefficient in q, where the
    un-normalised trace is q^{(2n)/2} (s_n - s_1)^2|_{x = alpha/sqrt q} but s_1 carries q^{(n-1)/2} relative... we track the q-power per
    monomial directly: the un-normalised (sum alpha^n - sum alpha)^2 = sum over monomials alpha^{mu} with mu in Z^2 (alpha_2^{-1} = alpha_2'/q)."""
    x1, x2 = sp.symbols('x1 x2')
    def s(k): return x1**k + x1**-k + x2**k + x2**-k
    # un-normalised: alpha_1 = sqrt(q) x1 etc.; s_k(alpha) = q^{k/2} s_k(x); so (s_n - s_1)^2(alpha) = q^n s_n(x)^2 - 2 q^{(n+1)/2} s_n s_1 + q s_1^2
    rt = sp.Symbol('r')   # r = sqrt q
    expr = sp.expand(rt**(2 * n) * s(n)**2 - 2 * rt**(n + 1) * s(n) * s(1) + rt**2 * s(1)**2)
    # collect monomials x1^i x2^j with coefficient in r
    P = sp.Poly(sp.expand(expr * x1**(2 * n + 2) * x2**(2 * n + 2)), x1, x2)
    mono = {}
    for (i, j), c in zip(P.monoms(), P.coeffs()):
        mono[(i - 2 * n - 2, j - 2 * n - 2)] = c
    out = {}
    done = set()
    for mu in list(mono):
        if mu in done: continue
        orbit = set(act(w, mu) for w in W); done |= orbit
        c = mono[mu]
        assert all(mono.get(m, 0) == c for m in orbit), (mu, [mono.get(m, 0) for m in orbit])
        for m in orbit:   # Brauer: orbit sum = sum of straightened characters; the character V_{a,b} un-normalised = r^{a+b} chi_{a,b}
            st = straighten(m)
            if st is None: continue
            sg, (a, b) = st
            out[(a, b)] = out.get((a, b), 0) + sg * c / rt**(a + b)
    return {k: sp.factor(sp.expand(v).subs(rt, sp.sqrt(q))) for k, v in out.items() if sp.expand(v) != 0}
if __name__ == '__main__':
    for n in [int(a) for a in sys.argv[1:]] or [7, 11, 13]:
        d = decompose(n)
        print('n = %d:' % n, '; '.join('c_%d,%d = %s' % (k[0], k[1], v) for k, v in sorted(d.items(), key=lambda t: (t[0][0] + t[0][1], t[0][1]))))
