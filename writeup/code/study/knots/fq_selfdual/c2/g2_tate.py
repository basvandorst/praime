# G = 2 (quintic family H_5, genus 2): Tate part of E_{a,b}(q) = sum_g chi_{a,b}(Frob_g) from the BFvdG dictionary with all cusp traces set to 0.
# Test of (*): deg_q Tate(E_{a,b}) <= d - 1 = 4 for all (a,b) != (0,0), a+b <= 14.  Then recombine with the Result-F coefficients c_ab(q)
# to get the Tate part of H_7 = sum_g (s_7 - s_1)^2 and the per-|lambda| contributions to E[(tr Theta^7)^2] - 4.
import sys, json, pickle
import sympy as sp
D = '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic/'
sys.path.insert(0, D); sys.path.insert(0, '/home/bas/praime/writeup/code/study/fq_quadratic')
import w1_theory as W
# zero all cusp-form traces (dimensions stay: they multiply Tate classes)
W.tnew = lambda k, lev, q: 0
W.tsign = lambda k, sgn, q: 0
def S1(k, q): return -q - 1 if k == 2 else 0
def SG02_full(k, q): return -q if k == 2 else 0
W.S1 = S1; W.SG02_full = SG02_full
def T_closed(a, b, q):
    if b == 0: return 0
    v = 0
    if a == b:
        c = 0 if b <= 2 else (2 if b == 7 else 1)
        v += -1 + c * (q**(b + 1) + q**(b + 2))
    return v
def E_tate(a, b, q):
    m = W.branching(a, b)
    if (a, b) == (0, 0): return q * (q - 1) * q**3
    if (a, b) == (2, 0): return q * (q - 1) * (q - 1)
    return q * (q - 1) * (W.eis(a, b, q) - W.product_locus(a, b, q, m) + W.endo(a, b, q) + W.lifts(a, b, q) + T_closed(a, b, q))
Q = sp.Symbol('q')
qs = W.qs
keys = sorted([tuple(map(int, k.split(','))) for k in W.Es], key=lambda t: (t[0] + t[1], t[1]))
tate = {}
print('primes used:', qs)
bad = 0
for (a, b) in keys:
    if a + b > 14 or (a + b) % 2: continue
    vals = [(q, E_tate(a, b, q)) for q in qs]
    # interpolate with the first 16 primes, check on the rest
    P = sp.interpolate(vals[:16], Q); P = sp.expand(P)
    ok = all(P.subs(Q, q) == v for q, v in vals[16:])
    tate[(a, b)] = P
    dg = sp.degree(P, Q) if P != 0 else -1
    flag = 'OK' if (dg <= 4 or (a, b) == (0, 0)) else 'VIOLATES (*)'
    if (a, b) != (0, 0) and dg > 4: bad += 1
    print('(%2d,%2d) |lambda|=%2d  Tate(E) = %-45s  deg %2d  poly-fit holds on held-out primes: %s  %s' % (a, b, a + b, sp.factor(P), dg, ok, flag))
print('violations of (*) among nonzero lambda:', bad)
# Result F coefficients of (s_7 - s_1)^2 = sum c_ab Tr V_ab (unnormalised characters)
c = {(0,0): Q*(4*Q**6+1), (2,0): 2*Q**3+1, (1,1): 1, (4,2): -2*Q, (8,0): -2, (6,2): 2, (4,4): -2*Q**3, (10,0): -Q**2, (6,4): 2*Q**2, (11,1): Q, (7,5): -2*Q, (14,0): 1, (13,1): -1, (7,7): 2}
H7T = sp.expand(sum(c[k] * tate[k] for k in c))
print('Tate part of H_7 from the dictionary:', H7T)
print('expected (Result F smooth part):      ', sp.expand(Q*(Q-1)*Q**2*(Q+1)*(4*Q**7-4*Q**6+2*Q**5-Q+1)))
ng = Q**4*(Q-1)   # #H_5
x = sp.Symbol('x')
tot = 0
print('per-lambda contribution to E_{H_5}[(s_7-s_1)^2]/q^7 - 4 (Tate), as series in x = 1/q:')
for k in c:
    if k == (0,0): continue
    term = sp.cancel(c[k] * tate[k] / (ng * Q**7)); tot += term
    print('  lambda=%s: %s' % (k, sp.series(term.subs(Q, 1/x), x, 0, 6).removeO()))
lam0 = sp.cancel(c[(0,0)] * tate[(0,0)] / (ng * Q**7))
print('  lambda=0 term:', sp.series(lam0.subs(Q, 1/x), x, 0, 8).removeO())
print('total E[(s7-s1)^2]/q^7 (Tate) =', sp.series(sp.cancel(tot + lam0).subs(Q, 1/x), x, 0, 8).removeO())
