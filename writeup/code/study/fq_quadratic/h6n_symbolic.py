"""Closed form of H6_7(q) = sum over squarefree sextics of (s_7 - s_1)^2, from
   E6_{a,b} = q(q^2-1) [e_c(A_2) (Petersen) - e_c(A_{1,1}) (closed form)] - E5_{a,b} (twisted dictionary, h7_closed),
   with the same decomposition coefficients c_{ab} as H_7 (h7_coeffs.json).  Symbols: a_k = Tr T_q | S_k(1), p_k = Tr T_{q^2} | S_k(1),
   t_k_2 etc. level 2.  Numeric check against the sextic histograms at every prime available."""
import sys, json, glob, re, numpy as np, sympy as sp
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
import w1_theory as W, m2_check as M
Q = sp.Symbol('q'); SYM = {}
def sym(name): return SYM.setdefault(name, sp.Symbol(name))
def tnew(k, lev, q):
    if W.dnew(k, lev) == 0: return 0
    return sym('t%d_%d' % (k, lev)) if lev > 1 else sym('a%d' % k)
def tsign(k, sgn, q):
    if W.dsign(k, sgn) == 0: return 0
    return sym('t%d_2%s' % (k, 'p' if sgn > 0 else 'm'))
W.tnew = tnew; W.tsign = tsign
W.S1 = lambda k, q: -q - 1 if k == 2 else tnew(k, 1, q)
W.SG02_full = lambda k, q: -q if k == 2 else tnew(k, 2, q) + 2 * tnew(k, 1, q)
import hn_closed as H
NN = H.N_ARG
H.SIEG = lambda j, k, q: sym('lam_%d_%d' % (j, k)) if (j, k) in H.sieg else 0
# symbolic Petersen and A11
def S_sym(k, q):
    if k == 2: return -q - 1
    if M.s(k) == 0: return 0
    return sym('a%d' % k)
def petersen_sym(a, b, q):
    v = -M.s(a + b + 4) * S_sym(a - b + 2, q) * q**(b + 1) + M.s(a - b + 2) - M.s(a + b + 4) * q**(b + 1) - S_sym(a + 3, q) + S_sym(b + 2, q) + (1 if a % 2 == 0 else 0)
    if a == b and b % 2 == 1: v -= M.s(2 * b + 4) * (S_sym(2 * b + 4, q) + q**(b + 1) + q**(b + 2))
    if (a - b, b + 3) in M.L1: v -= sym('mu_%d_%d' % (a - b, b + 3))      # genuine level-1 Siegel forms
    return v
def e1_sym(i, q):
    if i == 0: return q
    if i % 2: return 0
    return -S_sym(i + 2, q) - 1
def psi2_sym(i, q):
    if i == 0: return q * q
    if i % 2: return 0
    k = i + 2
    if M.s(k) == 0: return -1
    return -(sym('p%d' % k) - M.s(k) * q**(k - 1) + 1)
def A11_sym(a, b, q):
    m = W.branching(a, b); v = 0
    for (i, j), c in m.items():
        e = (a + b - i - j) // 2
        if i > j: v += c * e1_sym(i, q) * e1_sym(j, q) * q**e
        elif i == j: v += c * sp.Rational(1, 2) * (e1_sym(i, q)**2 + (-1)**b * psi2_sym(i, q)) * q**e
    return v
def E6_sym(a, b, q):
    if (a, b) == (0, 0): return q * (q * q - 1) * q**3 - H.E_closed(0, 0, q)
    return q * (q * q - 1) * (petersen_sym(a, b, q) - A11_sym(a, b, q)) - H.E_closed(a, b, q)
cmap = {tuple(int(x) for x in k.strip('()').split(',')): sp.sympify(v) for k, v in json.load(open(H.D + 'h%d_coeffs.json' % NN)).items()}
H6 = sp.expand(sum(c * E6_sym(k[0], k[1], Q) for k, c in cmap.items()))
open(H.D + 'h6_%d_sym.txt' % NN, 'w').write(str(H6))
H6n = sp.expand(sp.cancel(H6 / (Q * (Q - 1))))
print('H6_%d/(q(q-1)) =' % NN)
syms = sorted(SYM.values(), key=str)
P = sp.Poly(H6n, *syms)
for mon, coef in zip(P.monoms(), P.coeffs()):
    name = '*'.join('%s^%d' % (s_, e) if e > 1 else str(s_) for s_, e in zip(syms, mon) if e) or '1'
    print('   [%s] * (%s)' % (name, sp.factor(coef)))
# numeric check
tr = W.pt['traces']; tr2 = json.load(open(H.D + 'pari_tr2.json'))
def psums(a1, a2, q, top):
    e = [1, -a1, a2, -q * a1, q * q]; t = {1: e[1]}
    t[2] = e[1] * t[1] - 2 * e[2]; t[3] = e[1] * t[2] - e[2] * t[1] + 3 * e[3]; t[4] = e[1] * t[3] - e[2] * t[2] + e[3] * t[1] - 4 * e[4]
    for k in range(5, top + 1): t[k] = e[1] * t[k - 1] - e[2] * t[k - 2] + e[3] * t[k - 3] - e[4] * t[k - 4]
    return t
ok = True
for fn in sorted(glob.glob(H.D + 'sextic_hist_*.npz')):
    q = int(re.search(r'_(\d+)\.npz', fn).group(1)); z = np.load(fn)
    direct = sum(int(w) * (psums(int(x), int(y), q, NN)[NN] - psums(int(x), int(y), q, NN)[1])**2 for x, y, w in zip(z['a1'], z['a2'], z['w']))
    vals = {Q: q}
    for name, s_ in SYM.items():
        if name.startswith('a'): vals[s_] = int(tr[name[1:]]['G1'][str(q)])
        elif name.startswith('p'): vals[s_] = int(tr2[name[1:]][str(q)])
        elif name.startswith('lam'): _, j, k = name.split('_'); vals[s_] = H.sieg[(int(j), int(k))][q]
        elif name.startswith('mu'): _, j, k = name.split('_'); vals[s_] = M.L1[(int(j), int(k))][q]
        else:
            k, rest = name[1:].split('_'); vals[s_] = int(tr[k][{'2': 'G2new', '4': 'G4new', '2p': 'G2new_plus', '2m': 'G2new_minus'}[rest]][str(q)])
    v = H6.subs(vals)
    print('q = %d: direct H6_%d = %d, closed form = %s, %s' % (q, NN, direct, v, 'PASS' if v == direct else 'FAIL'))
    ok &= (v == direct)
print('H6_%d closed form == direct on all sextic primes: %s' % (NN, ok))
