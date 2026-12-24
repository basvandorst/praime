"""Symbolic closed form of H_7 from the assembled E_{a,b}: Hecke traces replaced by symbols, q symbolic."""
import sys, json, sympy as sp
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
import w1_theory as W, rule_test
Q = sp.Symbol('q'); SYM = {}
def sym(name):
    return SYM.setdefault(name, sp.Symbol(name))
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
cmap = {tuple(int(x) for x in k.strip('()').split(',')): sp.sympify(v) for k, v in json.load(open(H.D + 'h%d_coeffs.json' % NN)).items()}
H7 = sp.expand(sum(c * H.E_closed(k[0], k[1], Q) for k, c in cmap.items()))
open(H.D + 'h%d_sym.txt' % NN, 'w').write(str(H7))
print('local systems with nonzero coefficient:', sorted(cmap))
H7n = sp.expand(sp.cancel(H7 / (Q * (Q - 1))))
print('H_%d/(q(q-1)) =' % NN)
P = sp.Poly(H7n, *sorted(SYM.values(), key=str))
for mon, coef in zip(P.monoms(), P.coeffs()):
    name = '*'.join('%s^%d' % (s, e) if e > 1 else str(s) for s, e in zip(sorted(SYM.values(), key=str), mon) if e) or '1'
    print('   [%s] * (%s)' % (name, sp.factor(coef)))
# numeric check at q = 3 with real traces
import w1_theory as W2
vals = {Q: 3}
for name, s_ in SYM.items():
    if name.startswith('a'): vals[s_] = W.pt['traces'][name[1:]]['G1']['3']
    elif name.startswith('lam'): _, j, k = name.split('_'); vals[s_] = H.sieg[(int(j), int(k))][3]
    elif name.startswith('p'): vals[s_] = 0
    else:
        k, rest = name[1:].split('_'); k = int(k)
        vals[s_] = W.pt['traces'][str(k)][{'2': 'G2new', '4': 'G4new', '2p': 'G2new_plus', '2m': 'G2new_minus'}[rest]]['3']
print('numeric H_%d(3) from the symbolic form:' % NN, H7.subs(vals))
