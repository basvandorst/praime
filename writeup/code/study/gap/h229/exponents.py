"""h229 P1: the exponent a non-linearising locator must hit, per degree d.
Total (top-dominated, sections 268/270): Y^((1+cd)/(2(d+1))).  Beat Y^(1/3) => c < c*(d).
Architecture floor: per-piece cost M + 2N/M >= 2 sqrt(2N), so c >= 1/2 always."""
import sympy as sp, json

c, d = sp.symbols('c d', positive=True)
total = (1 + c*d) / (2*(d + 1))

cstar = sp.solve(sp.Eq(total, sp.Rational(1, 3)), c)[0]
print("total exponent      :", sp.simplify(total))
print("c*(d) solving = 1/3 :", sp.simplify(cstar), "=", sp.simplify(sp.Rational(2,3) - 1/(3*d)))
print("identical           :", sp.simplify(cstar - (sp.Rational(2,3) - 1/(3*d))) == 0)
print("limit d->oo         :", sp.limit(cstar, d, sp.oo))

rows = []
for dv in (1, 2, 3, 4, 5, 6, 10, 20):
    cs = sp.Rational(2, 3) - sp.Rational(1, 3*dv)
    tot_half = sp.simplify(total.subs({c: sp.Rational(1, 2), d: dv}))
    rows.append(dict(d=dv, c_star=str(cs), c_star_f=float(cs),
                     total_at_c_half=str(tot_half), total_at_c_half_f=float(tot_half),
                     beats_third_at_c_half=bool(tot_half < sp.Rational(1, 3)),
                     slack_over_output_floor=float(cs - sp.Rational(1, 2))))
    print(f"  d={dv:2d}  c*={str(cs):>6}={float(cs):.4f}   total(c=1/2)={str(tot_half):>5}"
          f"={float(tot_half):.4f}  beats 1/3: {bool(tot_half < sp.Rational(1,3))}"
          f"  slack above 1/2: {float(cs - sp.Rational(1,2)):+.4f}")

# the architecture floor, exactly
M = sp.symbols('M', positive=True); N = sp.symbols('N', positive=True)
cost = M + 2*N/M
Mopt = sp.solve(sp.diff(cost, M), M)[0]
print("\nfloor: M_opt =", Mopt, " min cost =", sp.simplify(cost.subs(M, Mopt)),
      "=> c >= 1/2 exactly")
print("c*(2) == 1/2 :", sp.Rational(2,3) - sp.Rational(1,6) == sp.Rational(1,2),
      "  => d=2 cannot BEAT Y^(1/3) in this architecture even with free location")
json.dump(dict(c_star_formula="2/3 - 1/(3d)", rows=rows,
               floor_min_cost="2*sqrt(2)*sqrt(N)", floor_c=0.5,
               d2_impossible=True), open("exponents.json", "w"), indent=1)
