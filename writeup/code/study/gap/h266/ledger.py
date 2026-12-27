"""P4: the contraction ledger, exact symbolic algebra."""
import sympy as sp
N, H, q, Y, c, k = sp.symbols('N H q Y c k', positive=True)
# dual length of a twisted sum of H terms near N with denominator q (stationary-phase
# threshold of the Voronoi kernel: phase 4 pi sqrt(n x)/q varies by < 1 across the support)
dual = q**2 * N / (2*sp.pi*H)**2
print("dual length K_eff          =", sp.simplify(dual))
# (i) full dyadic range H ~ N  -> the idea's q^2/N form
print("H ~ N gives K_eff          =", sp.simplify(dual.subs(H, N)), " (idea's q^2/N, up to 4 pi^2)")
print("contraction q^2/N < N  <=> q <", sp.solve(sp.Eq(q**2/N, N), q)[0], " -- NOT sqrt(N)")
# (ii) the fixed point of H -> N/H^2 (q = 1, no 2 pi)
fp = sp.solve(sp.Eq(N/H**2, H), H)
print("fixed point of H -> N/H^2  : H =", fp)
# (iii) the band: H = c Y^(1/3), N = Y
ratio = sp.simplify((q**2*Y/(c*Y**sp.Rational(1,3))**2) / (c*Y**sp.Rational(1,3)))
print("band ratio dual/primal     =", ratio, "  (c = 1.31 ->", sp.nsimplify(ratio.subs([(q,1),(c,sp.Rational(131,100))])), ")")
print("   numerically at q=1,c=1.31:", sp.N(ratio.subs([(q,1),(c,sp.Rational(131,100))])))
print("   so dual/primal = q^2/c^3, independent of Y; q=1,c=1 gives exactly", ratio.subs([(q,1),(c,1)]))
# with the 2 pi in place
ratio2 = sp.simplify((q**2*Y/(2*sp.pi*c*Y**sp.Rational(1,3))**2) / (c*Y**sp.Rational(1,3)))
print("with 2 pi kernel constant  :", ratio2, "=", sp.N(ratio2.subs([(q,1),(c,sp.Rational(131,100))])))
# (iv) how large may q be before even the H ~ N reading expands, on the band
print("band: dual<primal needs q^2 < c^3 =", sp.N(sp.Rational(131,100)**3), "-> q <=", sp.N(sp.sqrt(sp.Rational(131,100)**3)))

import json as _json, sympy as _sp
_c = _sp.Rational(131,100)
_json.dump({
 "dual_length_formula": "q^2 N/(2 pi H)^2",
 "idea_form_H_eq_N": "q^2/(4 pi^2 N)",
 "idea_criterion_qlt_sqrtN": "WRONG: q^2/N < N <=> q < N",
 "fixed_point_of_H_to_N_over_H2": "H = N^(1/3)",
 "band_ratio_dual_over_primal": "q^2/c^3 (independent of Y)",
 "c": str(_c),
 "c_cubed": str(_sp.N(_c**3)),
 "ratio_at_q1": str(_sp.N(1/_c**3)),
 "max_q_that_contracts": str(_sp.N(_sp.sqrt(_c**3))),
}, open("ledger.json","w"), indent=1)
print("ledger.json written")
