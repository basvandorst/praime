# Exact dual expansion of the CLASS SPLIT for mixed-type triples D' = p0 p p' (D' = 3 mod 4), odd primitive character chi = (-D'/.) of conductor D':
#   (E_c1 - E_c3)/2 * sqrt(D') = sum_{(a,2D')=1} mu(a) (pi^2/(2 a^2 Phihat(0))) sum_l chi(l) [Phi_s(l/(a^2 J^2)) - (1/2) chi(2) Phi_s(l/(2 a^2 J^2))]
# (Poisson for odd chi: sum_{n>=1} chi(n) Phi(n/X) = (X/sqrt q) sum_{m>=1} chi(m) Phi_s(m X/q), Phi_s(eta) = 2 int_0^inf Phi sin(2 pi eta x) dx, tau = i sqrt q.)
# Per-triple check (corr -> 1), deterministic part (l = j^2 in the first term, l = 2 j^2 in the second) = -K_odd^(p0)(J) exact, vs H1 and H0.
import sys, math, numpy as np; from kern_m import build; from kern_p0 import build_p0; from sympy import primerange, mobius
p0 = int(sys.argv[1]); Js = [float(x) for x in sys.argv[2:]]
X = np.linspace(0, 14, 28001); dX = X[1] - X[0]; PhiX = X**4 * np.exp(-X * X / 2)
ETA = np.linspace(0, 4.0, 8001); Phis = np.array([2 * dX * (PhiX * np.sin(2 * math.pi * e * X)).sum() for e in ETA]); PH0 = 3 * math.sqrt(2 * math.pi)
def phis(e): return np.interp(np.minimum(e, 4.0), ETA, Phis) * (e < 4.0)
K = build(4); Kp = build_p0(4, p0)
def leg_tab(r):
    t = -np.ones(r, dtype=np.int8); t[0] = 0; t[(np.arange(1, r) ** 2) % r] = 1; return t
PR = [p for p in primerange(100, 300)]; TAB = {r: leg_tab(r) for r in PR + [p0]}
trips = [(p, q) for i, p in enumerate(PR) for q in PR[i + 1:] if (p0 * p * q) % 4 == 3]
AMAX = 201; MU = [(a, int(mobius(a))) for a in range(1, AMAX + 1, 2) if mobius(a) != 0 and a % p0 != 0]
for J in Js:
    LM = int(4 * J * J * AMAX**2 * 2) + 2; L = np.arange(1, LM + 1); c = np.zeros(LM); c2 = np.zeros(LM)
    for a, mu in MU:
        e = L / (a * a * J * J); c += mu / a**2 * phis(e); c2 += mu / a**2 * phis(e / 2)
    c *= math.pi**2 / (2 * PH0); c2 *= -0.5 * math.pi**2 / (2 * PH0)
    issq = np.array([math.isqrt(int(l))**2 == l for l in L]); is2 = (L % 2 == 0) & np.array([math.isqrt(int(l) // 2)**2 == l // 2 for l in L])
    det = c[issq].sum() + c2[is2].sum()
    ex = []; tot = []
    for p, q in trips:
        D = p0 * p * q; M = D / J / J; KM = int(7.5 * M) + 1; k = np.arange(1, KM + 1, 2); sq = np.ones(len(k), dtype=bool)
        for d in range(3, math.isqrt(KM) + 1, 2): sq[(d * d - 1) // 2::d * d] = False
        k = k[sq]; w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2)
        chi = np.ones(len(k))
        for r in (p0, p, q):
            v = TAB[r][k % r].astype(float)
            if r % 4 == 3: v = v * np.where(((k - 1) // 2) % 2 == 1, -1.0, 1.0)
            chi *= v
        c1 = k % 4 == 1; split = ((w[c1] * chi[c1]).sum() / w[c1].sum() - (w[~c1] * chi[~c1]).sum() / w[~c1].sum()) / 2 * math.sqrt(D)
        ex.append(split)
        # chi_{-D'}(l) = (-D'/l) Kronecker: for odd l, (-1/l)(D'/l) with (D'/l) = (l/D') * (-1)^{((l-1)/2)((D'-1)/2)} = (l/D') (-1)^{(l-1)/2} (D' = 3 mod 4); so (-D'/l) = (l/D') = (l/p0)(l/p)(l/q); even l: chi(2) chi(l/2)
        lp = TAB[p0][L % p0].astype(float) * TAB[p][L % p].astype(float) * TAB[q][L % q].astype(float)   # (l/D') Jacobi for all l (= 0 if gcd > 1)
        chi2 = (-D) % 8 in (1, 7); chi2 = 1.0 if ((-D) % 8) in (1, 7) else -1.0     # (-D'/2) = +1 iff -D' = 1 or 7 mod 8
        chiL = np.where(L % 2 == 1, lp, 0.0)
        # even l = 2 l': chi(2 l') = chi2 * chi(l'); chi(l') for odd l' from lp[l'-1]; for l' even recurse -> use v2 adic: chi(l) = chi2^{v2} * lp[odd part]
        v2 = np.zeros(LM, dtype=int); odd = L.copy()
        while True:
            m = odd % 2 == 0
            if not m.any(): break
            odd[m] //= 2; v2[m] += 1
        chiL = (chi2 ** v2) * lp[odd - 1]
        tot.append((chiL * (c + chi2 * c2)).sum())
    ex = np.array(ex); tot = np.array(tot)
    print('p0 = %d J = %.1f (n=%d): exact split mean %+.4f +- %.4f | dual model mean %+.4f | corr %.4f, sd diff %.4f | deterministic part %+.4f (=> K_odd^(p0) exact-dual = %+.4f) | H1 %+.4f, H0 %+.4f' % (p0, J, len(ex), ex.mean(), ex.std() / math.sqrt(len(ex)), tot.mean(), np.corrcoef(ex, tot)[0, 1], (ex - tot).std(), det, -det, Kp['Ko'](J)[0], K['Ko'](J)[0]), flush=True)
