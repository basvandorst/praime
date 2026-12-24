"""Dictionary test: E_{a,b}(q)/(q(q-1)) = Tr(Frob_q | e_c(M_2(w1), V_{a,b})) with M_2(w1) = genus-2 curves with one marked Weierstrass point,
and  e_c(M_2(w1), V) = e_c(A_2(w1), V) - e_c(A_{1,1}(w1), V),  A_{1,1}(w1) = Y_0(2) x A_1  (marked 2-torsion point on the first factor).
Product locus: V_{a,b}|Sp2xSp2 = sum m_ij V_i x V_j;  e_c(Y_0(2), V_i) = -S[Gamma_0(2), i+2]_full - 1 (i > 0 even; i = 0: L - 1; odd: 0),
e_c(A_1, V_j) = -S[j+2] - 1 (j > 0 even; j = 0: L; odd: 0).  Full space trace S[Gamma_0(2), k]_full = new + 2 * level-1.
Eisenstein part of A_2(w1) (BFvdG Cor. 4.5, regular (l,m) = (a,b)):
  dim S_{a-b+2}(Gamma_0(2)) - dim S_{a+b+4}(Gamma_0(2)) L^{b+1} + { 2(S[b+2] + 1)  (b even) ;  -2 S[a+3]  (b odd) },  level-1 S, dims of the FULL spaces.
Expanded endoscopy of the s[6]+s[5,1] part (Conj. 8.1, a != b; k = a+b+4, k' = a-b+2):
  -L^{b+1} [ tau_{1,k} S[G0(2),k']new + tau^-_k S^+[G0(2),k']new + tau^+_k S^-[G0(2),k']new + (2 tau_{1,k} + tau_{2,k}) S[1,k'] ].
Lifts in the s[6]+s[5,1] part (Conj. 7.4/7.6): only for a = b: b odd: s[6] x S_k(Gamma_0(1)) (Saito-Kurokawa, motive -S[k] - s_k(L^{a+2} + L^{b+1}));
  b even: s[5,1] x S^-_k(Gamma_0(2))new.  Vector-valued lifts (a != b) have no s[6]/s[5,1] component.
Output per (a,b): measured E/(q(q-1)) minus [Eis - product] (= what the inner cohomology must supply), as exact values on the primes,
and a check whether that remainder is 0, or matches -(endoscopy) or the level-2 Siegel traces.
"""
import sys, json, glob, re, pickle
import numpy as np, sympy as sp
from sympy import Rational
D = '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic/'
x1, x2 = sp.symbols('x1 x2')
sys.path.insert(0, D)
from sp4_chars import weyl
Es = json.load(open(D + 'genus2_local_E.json'))
qs = sorted(int(q) for q in Es['0,0'])
pt = json.load(open(D + 'pari_traces.json'))
def tnew(k, lev, q):
    lab = {1: 'G1', 2: 'G2new', 4: 'G4new'}[lev]
    return int(pt['traces'][str(k)][lab][str(q)]) if str(k) in pt['traces'] else 0
def tsign(k, sgn, q):
    lab = 'G2new_plus' if sgn > 0 else 'G2new_minus'
    return int(pt['traces'][str(k)][lab][str(q)]) if str(k) in pt['traces'] else 0
def dnew(k, lev):
    lab = {1: 'G1', 2: 'G2new', 4: 'G4new'}[lev]
    return int(pt['dims'][str(k)][lab]) if str(k) in pt['dims'] else 0
def dsign(k, sgn):
    lab = 'G2new_plus' if sgn > 0 else 'G2new_minus'
    return int(pt['dims'][str(k)][lab]) if str(k) in pt['dims'] else 0
def dim_full_G02(k): return dnew(k, 2) + 2 * dnew(k, 1)
def S1(k, q):   # level-1 motive trace; S[2] := -L - 1
    return -q - 1 if k == 2 else tnew(k, 1, q)
def SG02_full(k, q):  # S[Gamma_0(2), k] full; S[Gamma_0(2), 2] := -L (so that e_c(Y_0(2)) = L - 1)
    return -q if k == 2 else tnew(k, 2, q) + 2 * tnew(k, 1, q)

def branching(a, b):
    chi = sp.expand(weyl(a, b)); m = {}
    def chi1(i, x): return sp.expand(sum(x**(i - 2 * t) for t in range(i + 1)))
    while chi != 0:
        P = sp.Poly(chi, x1, x2, 1 / x1, 1 / x2) if False else None
        # pick the lexicographically highest monomial x1^i x2^j (i, j >= 0): its coefficient is m_ij
        terms = sp.Add.make_args(chi)
        best = None
        for t in terms:
            c, mon = t.as_coeff_Mul(); pw = sp.Poly(mon * x1**50 * x2**50, x1, x2).monoms()[0]
            i, j = pw[0] - 50, pw[1] - 50
            if best is None or (i, j) > best[0]: best = ((i, j), c)
        (i, j), c = best
        assert i >= 0 and j >= 0, (a, b, i, j)
        m[(i, j)] = int(c)
        chi = sp.expand(chi - c * chi1(i, x1) * chi1(j, x2))
    return m

import os
NCUSP = int(os.environ.get('NCUSP', '2'))   # Eisenstein classes of H^1_c(Y_0(2), V_i): one per cusp
def product_locus(a, b, q, m):
    tot = 0
    for (i, j), c in m.items():
        if i % 2 or j % 2: continue
        ei = (q - 1) if i == 0 else (-SG02_full(i + 2, q) - NCUSP)
        ej = q if j == 0 else (-S1(j + 2, q) - 1)
        tot += c * ei * ej * q**((a + b - i - j) // 2)   # Tate twist: V_i (x) V_j sits in V_{a,b} with multiplier power (a+b-i-j)/2
    return tot

def eis(a, b, q):
    v = dim_full_G02(a - b + 2) - dim_full_G02(a + b + 4) * q**(b + 1)
    v += 2 * (S1(b + 2, q) + 1) if b % 2 == 0 else -2 * S1(a + 3, q)
    return v

def endo(a, b, q):
    if a == b: return 0
    k, kp = a + b + 4, a - b + 2
    return -q**(b + 1) * (dnew(k, 1) * tnew(kp, 2, q) + dsign(k, -1) * tsign(kp, +1, q) + dsign(k, +1) * tsign(kp, -1, q) + (2 * dnew(k, 1) + dnew(k, 2)) * tnew(kp, 1, q))

def lifts(a, b, q):
    if a != b: return 0
    k = a + b + 4
    if b % 2 == 1:  # Saito-Kurokawa of level 1 in s[6]: motive -S[k] - s_k (L^{a+2} + L^{b+1})
        return -tnew(k, 1, q) - dnew(k, 1) * (q**(a + 2) + q**(b + 1))
    return -tsign(k, -1, q)   # b even: s[5,1] x S^-_k(Gamma_0(2))new (sign as for a cusp motive in odd degree; checked by the data)

if __name__ != '__main__': maxsum = -1
else: maxsum = int(sys.argv[1]) if len(sys.argv) > 1 else 10
for s in range(0, maxsum + 1, 2):
    for b in range(0, s // 2 + 1):
        a = s - b; key = '%d,%d' % (a, b)
        if key not in Es: continue
        m = branching(a, b)
        rows = []
        for q in qs:
            E = Rational(int(Es[key][str(q)]), q * (q - 1))
            rem = E - (eis(a, b, q) - product_locus(a, b, q, m))
            rows.append((q, E, rem, rem - endo(a, b, q) - lifts(a, b, q)))
        r0 = all(r[2] == 0 for r in rows); r1 = all(r[3] == 0 for r in rows)
        print('(%d,%d) branching %s' % (a, b, {k: v for k, v in sorted(m.items()) if k[0] % 2 == 0 and k[1] % 2 == 0}))
        print('      remainder (E - Eis + product) at q = %s: %s' % (qs[:5], [str(r[2]) for r in rows[:5]]), '-> ZERO' if r0 else '')
        print('      after endoscopy+lifts: %s' % ([str(r[3]) for r in rows[:5]]), '-> ZERO (dictionary exact)' if r1 else '', flush=True)
