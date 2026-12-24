"""1 - V'(q; n, 2n-4) and 1 - V'(q; n, 2n-5) in closed form for prime n from the symbolic H_n, H6_n (hN_sym.txt, h6_N_sym.txt)."""
import sys, json, sympy as sp
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
n = int(sys.argv[1]); D = '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic/'
q = sp.Symbol('q')
H = sp.sympify(open(D + 'h%d_sym.txt' % n).read()); H6 = sp.sympify(open(D + 'h6_%d_sym.txt' % n).read())
def S1(k):   # level-1 trace symbol or 0
    import w1_theory as W
    return sp.Symbol('a%d' % k) if W.dnew(k, 1) > 0 else 0
S2n2, S2n, Sn3, Sn1, Snm1 = S1(2*n+2), S1(2*n), S1(n+3), S1(n+1), S1(n-1)
I = (q**n - q) / n
W0 = I * (I - 1); W1 = -q * I; W2 = q * W0 + (q - 1) * W1
def A(Sk2, Sk): return q * (q - 1) * (q - 1 - Sk2 + q * Sk)
A2 = -q * (q - 1) * (1 + q**2); cnt = q**2 * (q - 1)
Ssum = A(S2n2, S2n) - 2 * A(Sn3, Sn1) - 2 * q * A(Sn1, Snm1) + A2 + (2 * q**n + 2 * q) * cnt
W3 = -q**3 * I + Ssum / n**2
W4 = q * (W3 + W2 - q * W1)
W5 = (H / n**2 - I * q**4 * (q - 1)) + q * (W3 - q * W1) + q**2 * W1
W6 = (H6 / n**2 - I * q**5 * (q - 1)) + q * (W4 - q * (q - 1) * W1 - q**2 * W0) + q**2 * (q - 1) * W1 + q**3 * W0
C = {0: W0}
for i, Wi in enumerate([W1, W2, W3, W4, W5, W6], 1): C[i] = C[i - 1] + Wi
def Cs(d):   # C*(d) = q^(d - m) C(m) with m = 2n - 2 - d ... pattern: C*(2n-4) = q^(n-3) C(2), C*(2n-5) = q^(n-4) C(3), ...
    m = 2 * n - 2 - d; return q**(n - 1 - m) * C[m]
def one_minus_V(d):
    off = (Cs(d) - Cs(d - 1)) - q * (Cs(d - 2) - Cs(d - 3))
    Dn = I * (q**d - q**(d - 1) - q**(d - n) + q**(d - n - 1))
    return sp.cancel(sp.together(-off / Dn))
syms = sorted(H.free_symbols | H6.free_symbols | {sp.Symbol('a%d' % k) for k in (2*n+2, 2*n, n+3, n+1, n-1)}, key=str)
syms = [s_ for s_ in syms if s_ != q]
out = {}
for d in (2 * n - 4, 2 * n - 5):
    E = one_minus_V(d); N, Dn = sp.fraction(sp.together(E))
    N = sp.expand(N); Dn = sp.factor(Dn)
    print("\n1 - V'(q; %d, %d) = [numerator] / [%s]" % (n, d, Dn))
    P = sp.Poly(N, *syms)
    for mon, coef in zip(P.monoms(), P.coeffs()):
        name = '*'.join(str(s_) for s_, e in zip(syms, mon) if e) or '1'
        print('   [%s] * (%s)' % (name, sp.factor(coef)))
    out[d] = str(E)
if n == 7:
    tr = json.load(open(D + 'pari_traces.json'))['traces']
    vals = {q: 3, sp.Symbol('a12'): int(tr['12']['G1']['3']), sp.Symbol('a16'): int(tr['16']['G1']['3']), sp.Symbol('a18'): int(tr['18']['G1']['3']), sp.Symbol('t14_2p'): int(tr['14']['G2new_plus']['3']), sp.Symbol('t16_2p'): int(tr['16']['G2new_plus']['3'])}
    for d, ref in ((10, sp.Rational(24525, 28418)), (9, sp.Rational(24885, 28418))):
        v = 1 - sp.sympify(out[d]).subs(vals); print("check n = 7, d = %d, q = 3: V' = %s, table %s, %s" % (d, v, ref, 'PASS' if v == ref else 'FAIL'))
json.dump(out, open(D + 'v%d.json' % n, 'w'))
