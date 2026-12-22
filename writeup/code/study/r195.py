"""Round 195 (preregister/round195.txt): the second-order law of the singular series in every residue
class r of every modulus q, from the Lambert series.  Z_r(q; lam) = sum_{n = r (q)} S(n) e^{-n/lam}
= lam c(q, r) + K(q, r) + o(1) with c, K in closed form (Hurwitz-zeta constant I_theta).
usage: python3 r195.py   (sieve of S to 3.2e6, lam = 3e4 and 1e5)"""
import math, json, cmath
import numpy as np
import mpmath as mp
from sympy import factorint, totient, divisors, primerange, primitive_root, gcd

C2 = 0.66016181584686957393
GAMMA = 0.5772156649015329
D = 3_200_000
LAMS = (3e4, 1e5)
QS = (6, 10, 12, 14, 18, 20, 30, 42, 15, 21, 35, 9, 25)
mp.mp.dps = 25

# ---------- singular series on even n <= D
sieve = np.ones(D + 1, bool); sieve[:2] = False
for i in range(2, int(D ** 0.5) + 1):
    if sieve[i]: sieve[i * i::i] = False
pr = np.nonzero(sieve)[0]
S = np.full(D + 1, 2 * C2); S[1::2] = 0
for p in pr[1:]:
    S[p::p] *= (p - 1) / (p - 2)
ev = np.arange(2, D + 1, 2); S = S[ev]
assert D > 30 * max(LAMS)

def class_sum(q, r, lam):
    sel = ev % q == r
    return float((S[sel] * np.exp(-ev[sel] / lam)).sum())

# ---------- characters mod q' (CRT), as arrays chi[a], a = 0..q'-1, chi[a] = 0 if gcd(a, q') > 1
def chars_mod(q):
    if q == 1:
        return [np.ones(1, complex)]
    f = factorint(q); comps = []
    for p, k in f.items():
        pk = p ** k
        if p == 2 and k >= 3:
            ind = {}
            for s in (0, 1):
                x = (-1) ** s % pk
                for t in range(2 ** (k - 2)):
                    ind[x] = (s, t); x = x * 5 % pk
            comps.append((pk, [lambda a, s=s, t=t, pk=pk, k=k, ind=ind: (lambda st: cmath.exp(2j * math.pi * (s * st[0] / 2 + t * st[1] / 2 ** (k - 2))))(ind[a % pk])
                               for s in range(2) for t in range(2 ** (k - 2))]))
        else:
            g = primitive_root(pk) if pk > 2 else 1
            phi = int(totient(pk)); ind = {}; x = 1
            for j in range(phi):
                ind[x] = j; x = x * g % pk
            comps.append((pk, [lambda a, j=j, phi=phi, pk=pk, ind=ind: cmath.exp(2j * math.pi * j * ind[a % pk] / phi) for j in range(phi)]))
    chis = [lambda a: 1.0]
    for pk, lst in comps:
        chis = [lambda a, c=c, l=l: c(a) * l(a) for c in chis for l in lst]
    out = []
    for chi in chis:
        arr = np.array([chi(a) if math.gcd(a, q) == 1 else 0.0 for a in range(q)], complex)
        out.append(arr)
    return out

PMAX = 2_000_000
plist = np.array(list(primerange(3, PMAX)), dtype=np.int64)
pf = plist.astype(float)

def B_chi(chi, qp, q):
    """B_chi = sum_{e2 odd squarefree, (e2, q) = 1} 2 C2 g(e2) chi(e2), chi non-principal mod q' = qp, q' | q.
    = 2 C2 L(1, chi) prod_{p | 2q, p not | q'} (1 - chi(p)/p) prod_{p not | 2q} (1 + chi(p)/(p-2)) (1 - chi(p)/p)."""
    L = complex(-sum(mp.mpc(complex(chi[a])) * mp.digamma(mp.mpf(a) / qp) for a in range(1, qp) if chi[a] != 0) / qp)
    cp = chi[plist % qp]
    mask = np.array([q % int(p) != 0 for p in plist])          # p not | q (p odd)
    prod = np.prod(((1 + cp / (pf - 2)) * (1 - cp / pf))[mask])
    extra = (1 - chi[2 % qp] / 2)                               # p = 2 always divides 2q and (2, q') = 1 needed
    if qp % 2 == 0: extra = 1.0                                 # chi(2) = 0 then
    for p in factorint(q):
        if p > 2 and qp % p != 0:
            extra *= (1 - chi[p % qp] / p)
    return 2 * C2 * L * extra * prod

def I_theta(theta):
    return float(mp.loggamma(theta) - 0.5 * mp.log(2 * mp.pi) - GAMMA * (0.5 - theta))

def g_of(n):  # prod_{p | n, p > 2} 1/(p-2)
    return math.prod(1 / (p - 2) for p in factorint(n) if p > 2)

def sqfree_divisors(n):
    return [d for d in divisors(n) if all(k == 1 for k in factorint(d).values())]

def mass_e2(q):
    """sum_{e2 odd squarefree, (e2, q) = 1} 2 C2 g(e2)/e2 = 2 C2 prod_{p not | 2q} (1 + 1/(p(p-2))) = 2 / prod_{p | q odd} (1 + 1/(p(p-2)))
    (2 C2 prod_{p > 2} (1 + 1/(p(p-2))) = 2 exactly, since the mean of S over even n is 2)."""
    return 2 / math.prod(1 + 1 / (p * (p - 2)) for p in factorint(q) if p > 2)

def predict(q, r, lam, odd_part=True):
    """returns (c, K) with Z_r = lam c + K"""
    kappa = math.prod((p - 2) / (p - 1) for p in factorint(q) if p > 2)
    Cq = kappa * (GAMMA + math.log(2) + sum(math.log(p) / (p - 1) for p in factorint(q) if p > 2))
    me2 = mass_e2(q)
    c = 0.0; K = 0.0
    for G in sqfree_divisors(math.gcd(q, r) if r else q):
        if (q % 2 == 0) != (G % 2 == 0):      # q even needs even G; q odd needs odd G
            continue
        qp = q // G; rho = (r // G) % qp
        gG = g_of(G)
        M = G * qp * (2 if G % 2 == 1 else 1)
        c += gG * me2 * (0.5 if G % 2 == 1 else 1.0) / q      # lam/(e q') = lam/(e1 q), e1 = 2 e2 if G odd
        chis = chars_mod(qp); phi = len(chis)
        units = [u for u in range(qp) if math.gcd(u, qp) == 1] if qp > 1 else [0]
        # B_chi for non-principal characters
        Bs = []
        for chi in chis:
            if np.allclose(chi[[u for u in range(qp) if math.gcd(u, qp) == 1]], 1): Bs.append(None); continue
            Bs.append(B_chi(chi, qp, q))
        two = 2 % qp
        for u in units:
            if qp == 1:
                theta = 1.0; uu = 0
            else:
                uinv = pow(u, -1, qp); m0 = (rho * uinv) % qp
                theta = (m0 if m0 else qp) / qp; uu = u
            Cu = Cq
            for chi, B in zip(chis, Bs):
                if B is None: continue
                Cu += (np.conj(chi[uu]) * (chi[two] if G % 2 == 1 else 1.0) * B).real
            Cu /= phi
            th_c = theta if odd_part else 0.5
            K += gG * ((0.5 - th_c) * ((kappa / phi) * math.log(lam / M) + Cu) + (kappa / phi) * I_theta(theta))
    return c, K

if __name__ == '__main__':
    res = {'lams': LAMS, 'D': D}
    worst = 0.0; worst_scale = True; ctrl = {}
    for q in QS:
        rows = {}; sumK = 0.0
        for r in range(q):
            c, K = predict(q, r, LAMS[1])
            if c < 1e-12: continue
            sumK += K
            zs = [class_sum(q, r, l) for l in LAMS]
            preds = [l * c + predict(q, r, l)[1] for l in LAMS]
            diffs = [z - p for z, p in zip(zs, preds)]
            _, K0 = predict(q, r, LAMS[1], odd_part=False)
            rows[r] = dict(c=c, K=K, Z=zs, pred=preds, diff=diffs, diff_noodd=zs[1] - LAMS[1] * c - K0)
            worst = max(worst, abs(diffs[1]))
            if abs(diffs[1]) > 3e-4 and abs(diffs[1]) > abs(diffs[0]): worst_scale = False
            print("q=%2d r=%2d  c %.6f  K %+.5f  Z-lam c: %+.5f (3e4) %+.5f (1e5)  diff %+.6f %+.6f  no-odd diff %+.5f"
                  % (q, r, c, K, zs[0] - LAMS[0] * c, zs[1] - LAMS[1] * c, diffs[0], diffs[1], rows[r]['diff_noodd']), flush=True)
        ident = sumK + 0.5 * math.log(2 * math.pi * LAMS[1])
        ctrl[q] = max(abs(v['diff_noodd']) for v in rows.values())
        print("   q=%d: sum_r K + 1/2 ln(2 pi lam) = %+.2e ; sum_r c = %.9f ; max no-odd diff %.4f" % (q, ident, sum(v['c'] for v in rows.values()), ctrl[q]), flush=True)
        res[q] = dict(rows=rows, identity=ident)
    h1 = worst < 1e-3 and worst_scale
    control = ctrl[10] > 0.02 and ctrl[14] > 0.02
    res['H1_pass'] = h1; res['control_pass'] = control; res['worst'] = worst
    print("\nH1 pass:", h1, " worst |diff| at 1e5:", worst, " control (q=10, 14 fail without odd part):", control)
    json.dump(res, open('r195.json', 'w'), indent=1, default=str)
