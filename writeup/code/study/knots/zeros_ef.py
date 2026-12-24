# Explicit-formula reconstruction of the weighted prime sums S(k) = sum_{p = 1 mod 4} (p/k) w(p), w(p) = log p / sqrt p * exp(-(log(p/X0))^2 / (2 s^2)),
# from the zeros of L(s, chi_{d1}) and L(s, chi_{-4 d1}) (d1 = +-k), for all odd squarefree k of the family M (window Phi_4(k/M)).
#   sum_n Lambda(n) chi(n) F(n) = - sum_rho Ft(rho) - 1_{chi even} Ft(0) + O(e^{-y0}),  F(x) = x^{-1/2} exp(-(log x - y0)^2/2s^2),
#   Ft(1/2 + i g) = s sqrt(2 pi) exp(i g y0 - g^2 s^2 / 2),  Ft(0) = s sqrt(2 pi) exp(-y0/2 + s^2/8).
# Then: validation per k; pair term exact vs kernel; decomposition of E[S^2] by zero height and by zero-pair type.
import sys, math, numpy as np; from sympy import primerange, primefactors; from kern_m import build
npz = sys.argv[1]; X0 = float(sys.argv[2]); S_ = float(sys.argv[3]); GC = [float(x) for x in sys.argv[4:]] or [1.0, 2.0, 4.0]
dat = np.load(npz, allow_pickle=True); k = dat['k']; Z1 = dat['Z1']; Z2 = dat['Z2']; T = float(dat['T']); M = float(dat['M'])
y0 = math.log(X0); K = build(4); w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2); Den = w.sum()
Pmax = int(X0 * math.exp(5 * S_)) + 1; Q = np.array([p for p in primerange(5, Pmax) if p % 4 == 1]); wp = np.log(Q) / np.sqrt(Q) * np.exp(-(np.log(Q / X0)) ** 2 / (2 * S_ * S_))
tabs = {int(p): (-np.ones(int(p), dtype=np.int8)) for p in Q}
for p, t in tabs.items(): t[0] = 0; t[(np.arange(1, p) ** 2) % p] = 1
S_ex = np.zeros(len(k)); P1w = np.zeros(len(k))
for i, p in enumerate(Q): v = tabs[int(p)][k % p].astype(float); S_ex += wp[i] * v; P1w += wp[i] ** 2 * (v != 0)
# prime powers n = p^j, j >= 2, all primes p (any residue), with (1/2)(chi_d1 + chi_d2)(p^j) = chi_d1(p)^j (1 + (-1)^{j (p-1)/2})/2  [chi_{-4}(p) = (-1)^{(p-1)/2}]
from sympy import jacobi_symbol
def chi_d1(d1, n):  # Kronecker (d1 / n) for odd prime n: Jacobi (d1 mod n / n)
    return jacobi_symbol(d1 % n, n)
pp_corr = np.zeros(len(k)); allp = [p for p in primerange(2, int(math.sqrt(Pmax)) + 2)]
F = lambda x: x ** -0.5 * np.exp(-(np.log(x) - y0) ** 2 / (2 * S_ * S_))
for p in allp:
    j = 2
    while p ** j < Pmax:
        n = p ** j; fac = math.log(p) * F(n)
        if p == 2: val = 0.0  # chi_d1(2) for d1 = 1 mod 4: (d1/2) Kronecker = +-1; chi_{-4}(2) = 0 -> (1/2)(chi_d1(2^j) + 0) ; handle below
        for ii, kk in enumerate(k):
            d1 = int(kk) if kk % 4 == 1 else -int(kk)
            if p == 2: c = 0.5 * ((1 if d1 % 8 == 1 else -1) ** j)   # Kronecker (d1/2) = 1 if d1 = +-1 mod 8 else -1; chi_{-4d1}(2) = 0
            elif kk % p == 0: c = 0.0
            else: c = (chi_d1(d1, p) ** j) * (1 + (-1) ** (j * ((p - 1) // 2))) / 2
            pp_corr[ii] += fac * c
        j += 1
# zeros side
A = S_ * math.sqrt(2 * math.pi)
def zsum(z, gmax=None):
    z = z if gmax is None else z[z <= gmax]
    return -A * 2 * (np.cos(z * y0) * np.exp(-z * z * S_ * S_ / 2)).sum()
Zs1 = np.array([zsum(z) for z in Z1]); Zs2 = np.array([zsum(z) for z in Z2])
ev1 = np.array([1.0 if (kk % 4 == 1) else 0.0 for kk in k]); ev2 = 1 - ev1   # chi_d1 even iff d1 > 0 iff k = 1 mod 4; chi_{-4d1} even iff -4d1 > 0 iff d1 < 0
Ft0 = A * math.exp(-y0 / 2 + S_ * S_ / 8); triv = -(ev1 + ev2) * Ft0 / 2
S_z = 0.5 * (Zs1 + Zs2) + triv - pp_corr
err = S_z - S_ex
print('M = %.0f, X0 = %.0f (X0/M = %.3f), s = %.2f: %d moduli, %d primes (weights sum %.2f), zeros to T = %.0f' % (M, X0, X0 / M, S_, len(k), len(Q), wp.sum(), T))
print('validation: max |S_zeros - S_exact| = %.4f, rms %.4f, rms S_exact %.3f  (tail of zero sum at T: %.1e)' % (np.abs(err).max(), np.sqrt((err ** 2).mean()), np.sqrt((S_ex ** 2).mean()), math.exp(-T * T * S_ * S_ / 2)))
# pair term: exact and kernel, in units of W^2
Wq = (wp / np.sqrt(Q)).sum() ** 2 - (wp ** 2 / Q).sum(); D = np.outer(Q.astype(float), Q.astype(float)); WW = np.outer(wp, wp); np.fill_diagonal(D, 0); m = D > 0
kern = -(WW[m] * D[m] ** -0.5 * K['Ks'](np.sqrt(D[m] / M))).sum(); exact = (w * (S_ex ** 2 - P1w)).sum() / Den; se = math.sqrt((w * w * (S_ex ** 2 - P1w) ** 2).sum()) / Den
print('pair term: exact %+.4f +- %.4f, kernel %+.4f, remainder %+.4f (%+.3f +- %.3f kernel units, W^2 = %.4f)' % (exact, se, kern, exact - kern, (exact - kern) / Wq, se / Wq, Wq))
# decomposition of E[S^2] on the zero side: S = Z + c, Z = (Zs1 + Zs2)/2, c = triv - pp_corr
Z = 0.5 * (Zs1 + Zs2); c = triv - pp_corr; E = lambda x: (w * x).sum() / Den
print('E[S^2] = %.4f = E[Z^2] %.4f + 2E[Zc] %.4f + E[c^2] %.4f;  E[P1w] = %.4f;  E[Z]^2 = %.4f (E[Z] = %.4f), Var Z = %.4f' % (E(S_ex ** 2), E(Z * Z), 2 * E(Z * c), E(c * c), E(P1w), E(Z) ** 2, E(Z), E(Z * Z) - E(Z) ** 2))
# by zero height: Z_<g from zeros with gamma <= g (both L-functions)
for g in GC:
    Zl = 0.5 * (np.array([zsum(z, g) for z in Z1]) + np.array([zsum(z, g) for z in Z2])); Zh = Z - Zl
    print('   zeros gamma <= %.1f: E[Z_low^2] %.4f  2E[Z_low Z_high] %.4f  E[Z_high^2] %.4f   E[Z_low] %.4f  (mean count of zeros <= g per L: %.2f)' % (g, E(Zl * Zl), 2 * E(Zl * Zh), E(Zh * Zh), E(Zl), np.mean([(z <= g).sum() for z in Z1] + [(z <= g).sum() for z in Z2])))
# same-L vs cross-L
print('   E[Zs1^2]/4 %.4f  E[Zs2^2]/4 %.4f  E[Zs1 Zs2]/2 %.4f' % (E(Zs1 ** 2) / 4, E(Zs2 ** 2) / 4, E(Zs1 * Zs2) / 2))
np.savez(npz.replace('.npz', '_ef_X%d.npz' % int(X0)), k=k, S_ex=S_ex, S_z=S_z, Zs1=Zs1, Zs2=Zs2, c=c, w=w)
