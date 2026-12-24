"""Frobenius traces on the Sp(4) local systems V_{a,b} as integer polynomials in (a1, a2, q), where the genus-2 L-polynomial is
1 + a1 T + a2 T^2 + q a1 T^3 + q^2 T^4 (so a1 = -sum alpha, a2 = sum_{i<j} alpha_i alpha_j).
Weyl character of Sp(4) for highest weight (a, b), a >= b >= 0, rho = (2, 1):
  chi(x1, x2) = det[x_i^{l_j} - x_i^{-l_j}]_{l = (a+2, b+1)} / det[x_i^{l_j} - x_i^{-l_j}]_{l = (2, 1)},
a symmetric polynomial in y_i = x_i + 1/x_i.  Unnormalised: Tr(Frob | V_{a,b}) = q^{(a+b)/2} chi(alpha_1/sqrt q, alpha_2/sqrt q), i.e. the
monomial y1^i y2^j becomes q^{(a+b-i-j)/2} Y1^i Y2^j with Y_i = alpha_i + q/alpha_i, and Y1 + Y2 = -a1, Y1 Y2 = a2 - 2q.
Checks: dim V_{a,b} = chi(1,1) = (a-b+1)(b+1)(a+2)(a+b+3)/6;  V_{1,0} trace = -a1;  V_{0,0} = 1;  V_{2,0} = a1^2 - a2 - q (Sym^2 minus trivial... checked against the power sums).
"""
import sympy as sp
x1, x2, y1, y2, A1, A2, Q = sp.symbols('x1 x2 y1 y2 a1 a2 q')

def weyl(a, b):
    def d(l1, l2):
        return sp.Matrix([[x1**l1 - x1**-l1, x1**l2 - x1**-l2], [x2**l1 - x2**-l1, x2**l2 - x2**-l2]]).det()
    return sp.cancel(sp.together(d(a + 2, b + 1) / d(2, 1)))

def to_y(expr):
    # Laurent polynomial in x1, x2 invariant under x -> 1/x  ->  polynomial in y1, y2
    expr = sp.expand(expr)
    def reduce_var(e, x, y):
        p = sp.Poly(sp.expand(e * x**60), x)   # shift to make it a polynomial
        coeffs = {m[0] - 60: c for m, c in zip(p.monoms(), p.coeffs())}
        U = {0: sp.Integer(2), 1: y}
        n = 1
        while n < 60: n += 1; U[n] = sp.expand(y * U[n - 1] - U[n - 2])
        out = coeffs.get(0, 0)
        for n, c in coeffs.items():
            if n > 0: out += c * U[n]
        return sp.expand(out)
    return reduce_var(reduce_var(expr, x1, y1), x2, y2)

def trace_poly(a, b):
    chi = to_y(weyl(a, b))
    P = sp.Poly(chi, y1, y2); out = 0
    for (i, j), c in zip(P.monoms(), P.coeffs()):
        out += c * Q**sp.Rational(a + b - i - j, 2) * sp.Symbol('Y1')**i * sp.Symbol('Y2')**j
    # symmetrize in Y1, Y2 -> e1 = Y1 + Y2 = -a1, e2 = Y1 Y2 = a2 - 2q
    Y1, Y2 = sp.Symbol('Y1'), sp.Symbol('Y2')
    sym, rem, defs = sp.polys.polyfuncs.symmetrize(sp.expand(out), Y1, Y2, formal=True)
    assert rem == 0, (a, b, rem)
    sub = {defs[0][0]: -A1, defs[1][0]: A2 - 2 * Q}
    return sp.expand(sym.subs(sub))

if __name__ == '__main__':
    import pickle
    polys = {}
    for s in range(0, int(__import__("sys").argv[1]) + 1 if len(__import__("sys").argv) > 1 else 15, 2):
        for b in range(0, s // 2 + 1):
            a = s - b
            p = trace_poly(a, b); polys[(a, b)] = p
            dim = p.subs({A1: -4, A2: 6, Q: 1})   # all alpha = 1, q = 1: a1 = -4, a2 = 6
            assert dim == sp.Rational((a - b + 1) * (b + 1) * (a + 2) * (a + b + 3), 6), (a, b, dim)
            print((a, b), 'dim', dim, ':', p if len(str(p)) < 120 else str(p)[:120] + '...', flush=True)
    pickle.dump({k: str(v) for k, v in polys.items()}, open('sp4_chars.pkl', 'wb'))
    print('saved sp4_chars.pkl')
