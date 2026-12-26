"""h229 (out of directive scope, flagged): if a piece must satisfy Taylor error < 1/M rather
than < 1 -- forced by floordiff.py's constant 1/(d+2) mismatch fraction -- the piece shortens
to ell = (x^(d+2)/(Y M))^(1/(d+1)) with M = sqrt(ell).  Re-price at the dominant scale x=sqrt(Y)."""
import sympy as sp, json
d = sp.symbols('d', positive=True)
L = sp.symbols('L', positive=True)          # exponent of Y in ell
# ell^(d+1) = x^(d+2)/(Y*sqrt(ell)) at x = Y^(1/2):
eq = sp.Eq((d + 1) * L + L / 2, sp.Rational(1, 2) * (d + 2) - 1)
Lsol = sp.solve(eq, L)[0]
per_piece = Lsol / 2                        # sqrt(ell)
pieces = sp.Rational(1, 2) - Lsol           # x / ell
total = sp.simplify(per_piece + pieces)
print("ell exponent      :", sp.simplify(Lsol))
print("total exponent    :", total)
rows = []
for dv in (2, 3, 4, 5, 6, 10):
    t = sp.nsimplify(total.subs(d, dv))
    rows.append(dict(d=dv, total=str(t), total_f=float(t), beats=bool(t < sp.Rational(1, 3))))
    print(f"  d={dv:2d}: total = {str(t):>6} = {float(t):.4f}   beats 1/3: {bool(t < sp.Rational(1,3))}")
print("\nmismatch-fraction law 1/(d+2):", [(k, float(sp.Rational(1, k + 2))) for k in (2, 3)])
json.dump(dict(ell_exponent=str(sp.simplify(Lsol)), total=str(total), rows=rows),
          open("reprice.json", "w"), indent=1)
