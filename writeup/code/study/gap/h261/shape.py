"""Idea 38, item 4: the algebraic structure of theta_n = [s^{n+1}](1/B), over Z.
P2: total degree <= 2 in (b_2..b_n) with b_1 a parameter.
P4: quadratic part = sum_j b_j b_{n+1-j}.
P3: after b_1 = beta, the form in (b_2..b_{n-1}) is nondegenerate, det independent of beta."""
import sympy as sp, json, sys

def theta(n):
    b = sp.symbols(f'b1:{n+1}')
    c = [sp.Integer(1)]
    for k in range(1, n+2):
        c.append(sp.expand(-sum(b[j-1]*c[k-j] for j in range(1, min(k, n)+1))))
    return sp.expand(c[n+1]), b

out = {}
for n in range(1, 9):
    th, b = theta(n)
    P = sp.Poly(th, *b)
    # P2: degree in b_2..b_n only
    deg_rest = max(sum(m[1:]) for m in P.monoms())
    # P4: quadratic part
    quad = sum(co*sp.prod([bb**e for bb, e in zip(b, m)])
               for m, co in zip(P.monoms(), P.coeffs()) if sum(m) == 2)
    want = sp.expand(sum(b[j]*b[n-1-j] for j in range(n)))
    # P3: fix b_1 = beta, Hessian in b_2..b_{n-1}
    det = None
    if n >= 3:
        beta = sp.Symbol('beta')
        rest = b[1:n-1]
        thb = th.subs(b[0], beta)
        H = sp.Matrix(len(rest), len(rest),
                      lambda i, j: sp.Rational(1,2)*sp.diff(thb, rest[i], rest[j]))
        det = sp.factor(sp.expand(H.det()))
    out[n] = dict(deg_in_rest=int(deg_rest), quad=str(quad),
                  quad_is_antidiag=bool(sp.expand(quad-want) == 0), det=str(det))
    print(f"n={n}: deg in (b_2..b_n) = {deg_rest};  quad part = {quad};"
          f"  == sum b_j b_(n+1-j)? {out[n]['quad_is_antidiag']};  det M(beta) = {det}", flush=True)
json.dump(out, open('shape.json', 'w'), indent=1)
