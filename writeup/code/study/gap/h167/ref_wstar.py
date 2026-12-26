#!/usr/bin/env python3
"""Referee h162: own implementation of the criterion for W*(D), brute-force check over Q and F_2
on all sets of distinct periods with sum <= 20, middle coefficients of prod_{2<=m<=q} Phi_m (q<=60),
F_2 thresholds for {1..q}, and the constant inequality 8 sqrt(Phi(q)) + 1 <= 4.6 q + 4."""
import itertools, json, math, sys
from fractions import Fraction
from sympy import cyclotomic_poly, Poly, symbols, totient, divisors
x = symbols('x')

# ---------- polynomials over Z (lists of ints, low degree first) ----------
def pmul(a, b):
    r = [0]*(len(a)+len(b)-1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                r[i+j] += ai*bj
    return r
def pdivexact(a, b):
    # exact division of integer polynomials, b monic-ish (leading +-1)
    a = a[:]; q = [0]*(len(a)-len(b)+1)
    lb = b[-1]
    for i in range(len(q)-1, -1, -1):
        c = a[i+len(b)-1]
        assert c % lb == 0
        q[i] = c//lb
        for j, bj in enumerate(b):
            a[i+j] -= q[i]*bj
    assert all(v == 0 for v in a)
    return q
def pmod2(a):
    return [v % 2 for v in a]
def pmul2(a, b): return pmod2(pmul(a, b))
def pdiv2(a, b):
    a = pmod2(a)[:]; q = [0]*(len(a)-len(b)+1)
    for i in range(len(q)-1, -1, -1):
        c = a[i+len(b)-1] % 2
        q[i] = c
        if c:
            for j, bj in enumerate(b):
                a[i+j] = (a[i+j] - bj) % 2
    assert all(v % 2 == 0 for v in a)
    return q
def pgcd2(a, b):
    a = pmod2(a); b = pmod2(b)
    def strip(p):
        while len(p) > 1 and p[-1] == 0: p = p[:-1]
        return p
    a, b = strip(a), strip(b)
    while any(b):
        # a mod b
        a = a[:]
        while len(a) >= len(b) and any(a):
            if a[-1]:
                s = len(a)-len(b)
                for j, bj in enumerate(b): a[s+j] = (a[s+j]-bj) % 2
            a = strip(a) if len(a) > 1 else a
            if len(a) < len(b): break
            if a[-1] == 0 and len(a) > 1: a = strip(a)
            if len(a) < len(b): break
            if not a[-1]: break
        a, b = b, strip(a)
    return a
def lcm2(ps):
    L = [1]
    for p in ps:
        g = pgcd2(L, p)
        L = pdiv2(pmul2(L, p), g)
    return L

def cyclo(m):
    return [int(c) for c in reversed(Poly(cyclotomic_poly(m, x), x).all_coeffs())]

def lcm_Q(D):
    M = set()
    for d in D: M |= set(divisors(d))
    P = [1]
    for m in sorted(M): P = pmul(P, cyclo(m))
    return P, sorted(M)
def lcm_F2(D):
    return lcm2([[1] + [0]*(d-1) + [1] for d in D])  # x^d - 1 = x^d + 1 over F2

def R_from_P(P, field):
    # R = P/(1-x): coefficients are partial sums r_L = sum_{i<=L} c_i (for L <= g-1)
    g = len(P)-1
    r = []; s = 0
    for L in range(g):
        s += P[L]
        r.append(s % 2 if field == 2 else s)
    # sanity: full sum = P(1) = 0
    assert (sum(P) % 2 == 0) if field == 2 else sum(P) == 0
    return r

def wstar_criterion(D, field):
    P = lcm_F2(D) if field == 2 else lcm_Q(D)[0]
    g = len(P)-1
    r = R_from_P(P, field)
    # representable on [1,2W] iff 2W<g or r_L==0 for all L in [g-W, W-1]
    W = 1
    while True:
        if 2*W >= g and any(r[L] != 0 for L in range(g-W, W)):
            return W, g
        W += 1

def wstar_brute(D, field, Wmax):
    # exact rank: is s_W in the span of periodic sequences on [1, 2W]?
    for W in range(1, Wmax+1):
        N = 2*W
        rows = []
        for d in D:
            for s in range(d):
                rows.append([1 if (n % d) == s else 0 for n in range(N)])
        target = [1 if n < W else 0 for n in range(N)]
        if not in_span(rows, target, field):
            return W
    return None

def in_span(rows, target, field):
    # Gaussian elimination over Q (Fraction) or F2
    import copy
    if field == 2:
        M = [r[:] for r in rows]; t = target[:]
        n = len(t); piv = []
        # reduce rows to echelon
        basis = []
        for r in M:
            v = r[:]
            for (p, b) in basis:
                if v[p]: v = [(a ^ c) for a, c in zip(v, b)]
            if any(v):
                p = next(i for i, a in enumerate(v) if a)
                basis.append((p, v))
        v = t[:]
        for (p, b) in basis:
            if v[p]: v = [(a ^ c) for a, c in zip(v, b)]
        return not any(v)
    else:
        basis = []
        for r in rows:
            v = [Fraction(a) for a in r]
            for (p, b) in basis:
                if v[p]:
                    f = v[p]/b[p]; v = [a - f*c for a, c in zip(v, b)]
            if any(v):
                p = next(i for i, a in enumerate(v) if a)
                basis.append((p, v))
        v = [Fraction(a) for a in target]
        for (p, b) in basis:
            if v[p]:
                f = v[p]/b[p]; v = [a - f*c for a, c in zip(v, b)]
        return not any(v)

out = {}
# ---- item 1: criterion vs brute force on all sets with sum <= 20 (both fields)
def sets_with_sum_le(S):
    res = []
    def rec(start, remaining, cur):
        if cur: res.append(tuple(cur))
        for d in range(start, remaining+1):
            rec(d+1, remaining-d, cur+[d])
    rec(1, S, [])
    return res
allsets = sets_with_sum_le(20)
brute_sets = [D for D in allsets if sum(D) <= 13] + [(5,6,7),(6,25),(2,3,4,5,6),(1,2,3,4,5,6,7)]
print("number of sets", len(allsets))
mism = []; cnt = 0; maxratio = 0
for D in allsets:
    for field in (0, 2):
        Wc, g = wstar_criterion(D, field)
        Wb = wstar_brute(D, field, 1+sum(D)) if D in brute_sets else Wc
        cnt += 1
        if Wc != Wb: mism.append((D, field, Wc, Wb))
        # corollaries
        assert Wc <= g <= sum(D), (D, field, Wc, g)
        assert Wc >= math.ceil(g/2), (D, field, Wc, g)
print("checked", cnt, "mismatches", len(mism), mism[:5])
out['item1'] = {'sets': len(allsets), 'checks': cnt, 'mismatches': mism}
# degree over F2 equals degree over Q for all sets?
degdiff = [(D, len(lcm_Q(D)[0])-1, len(lcm_F2(D))-1) for D in allsets if len(lcm_Q(D)[0]) != len(lcm_F2(D))]
print("degree differences Q vs F2:", len(degdiff), degdiff[:5])
out['degdiff'] = degdiff[:20]

# ---- item 3: full sets {1..q}: Phi(q), middle coefficients of R over Z, W* over Q and F2
full = {}
for q in range(1, 61):
    D = list(range(1, q+1))
    P, M = lcm_Q(D); g = len(P)-1
    Phi = sum(int(totient(m)) for m in range(1, q+1))
    assert g == Phi
    r = R_from_P(P, 0)
    # middle coefficients: indices around (g-1)/2
    if g % 2 == 1:
        mids = [r[(g-1)//2]]
    else:
        mids = [r[g//2-1], r[g//2]]
    Wq, _ = wstar_criterion(D, 0)
    W2, g2 = wstar_criterion(D, 2)
    full[q] = {'Phi': Phi, 'g_F2': g2, 'mid': mids, 'Wstar_Q': Wq, 'Wstar_F2': W2,
               'floor_g2_plus1': g//2+1, 'off_F2': W2-(g//2+1), 'const': 8*math.sqrt(Phi)+1}
    if q in (5, 10, 20, 30, 40, 50, 60) or any(m == 0 for m in mids):
        print(q, full[q])
out['full'] = full
zero_mid = [q for q in full if any(m == 0 for m in full[q]['mid'])]
print("q <= 60 with vanishing middle coefficient over Z:", zero_mid)
print("max |middle coeff| up to 60:", max(abs(m) for q in full for m in full[q]['mid']))

# ---- item 4: constant inequality
NN=20000; phi=list(range(NN+1))
for p in range(2,NN+1):
    if phi[p]==p:
        for k in range(p,NN+1,p): phi[k]-=phi[k]//p
Phis=[0]*(NN+1)
for q in range(1,NN+1): Phis[q]=Phis[q-1]+phi[q]
bad = [q for q in range(1, NN+1) if 8*math.sqrt(Phis[q])+1 > 4.6*q+4]
print("q where 8 sqrt(Phi)+1 > 4.6q+4 (q<=20000):", bad[:10], len(bad))
out['const_bad'] = bad[:50]
# also bound Phi(q) <= 3q^2/pi^2 + 2 q log q ?
viol = []
for q in range(1, NN+1):
    Phi_run = Phis[q]
    if Phi_run > 3*q*q/math.pi**2 + 2*q*math.log(q+1):
        viol.append(q)
print("q where Phi(q) > 3q^2/pi^2 + 2 q log(q+1):", viol[:10], len(viol))
out['Phi_bound_viol'] = viol[:20]
json.dump(out, open('/tmp/claude-1000/s/369893850648/scratchpad/gapH167/ref_wstar.json', 'w'), indent=1, default=str)
