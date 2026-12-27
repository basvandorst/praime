"""Idea 39, P1 and P5: the break-even scales, exactly.

From BHMT Theorem 13 (Counting), with k = 1 and M evaluations of f,

    |t' - t|  <=  2 pi sqrt(t (N-t)) / M  +  pi^2 N / M^2 .

The rounding estimator is exact iff this is < 1/2.  Write t = N/L (L = ln p,
the prime density in the window is 1/L).  Then sqrt(t(N-t)) = N sqrt(L-1)/L
and the condition reads

    2 pi N sqrt(L-1) / (L M)  +  pi^2 N / M^2  <  1/2 .

Dropping the (lower order) second term, M > 4 pi N sqrt(L-1)/L.  The quantum
call count equals the classical candidate count N when 4 pi sqrt(L-1)/L = 1,
and is half of it when 4 pi sqrt(L-1)/L = 1/2.  Both are quadratics in L.

Everything here is exact (sympy), no floats in the algebra.
"""
import sympy as sp

L = sp.symbols('L', positive=True)
pi = sp.pi

out = {}

# ---- P1: break-even and factor-two scales -------------------------------
for name, rhs in (("breakeven", sp.Integer(1)), ("factor2", sp.Rational(1, 2))):
    eq = sp.Eq(4 * pi * sp.sqrt(L - 1) / L, rhs)
    # square: 16 pi^2 (L-1) = rhs^2 L^2
    quad = sp.expand(rhs**2 * L**2 - 16 * pi**2 * (L - 1))
    roots = sp.solve(sp.Eq(quad, 0), L)
    big = max(roots, key=lambda r: sp.N(r))
    log10p = big / sp.log(10)
    out[name] = (sp.nsimplify(quad), [sp.N(r, 12) for r in roots],
                 sp.N(big, 12), sp.N(log10p, 12))
    print(f"{name}: quadratic 0 = {sp.expand(quad)}")
    print(f"   roots L = {[str(sp.N(r,10)) for r in roots]}")
    print(f"   large root L = {sp.N(big, 10)}   log10 p = {sp.N(log10p, 10)}")

# exact closed forms
bq = out["breakeven"]
print("\nexact large roots:")
print("  breakeven L = 8 pi^2 + sqrt(64 pi^4 - 16 pi^2) =",
      sp.N(8 * pi**2 + sp.sqrt(64 * pi**4 - 16 * pi**2), 12))
print("  factor2   L = 32 pi^2 + sqrt(1024 pi^4 - 64 pi^2) =",
      sp.N(32 * pi**2 + sp.sqrt(1024 * pi**4 - 64 * pi**2), 12))

# ---- the saving factor at the project's own scales ----------------------
print("\nsaving factor N / M_exact = L / (4 pi sqrt(L-1)) with the BHMT constant,")
print("and the information-theoretic ceiling L/sqrt(L-1) ~ sqrt(L):")
print(f"{'log10 p':>8} {'L=ln p':>10} {'BHMT saving':>13} {'ceiling sqrt(L)':>16}")
for k in (8, 12, 20, 24, 48, 68, 274, 1000):
    Lv = sp.log(sp.Integer(10)**k)
    bhmt = Lv / (4 * pi * sp.sqrt(Lv - 1))
    ceil = Lv / sp.sqrt(Lv - 1)
    print(f"{k:>8} {float(Lv):>10.4f} {float(bhmt):>13.5f} {float(ceil):>16.5f}")

# ---- P5: the dyadic composition constant --------------------------------
j = sp.symbols('j', nonnegative=True, integer=True)
S = sp.summation(2**(-j * sp.Rational(1, 2)), (j, 0, sp.oo))
print("\nP5: sum_{j>=0} 2^{-j/2} =", sp.simplify(S), "=", sp.N(sp.simplify(S), 12))
print("    equals 2 + sqrt(2)?", sp.simplify(S - (2 + sp.sqrt(2))) == 0)

# ---- the luck-free resolution floor: M_res = 2 pi sqrt(t(N-t)) ----------
# grid spacing of the estimator in t-units is 2 pi sqrt(t(N-t)) / M; below
# M = 2 pi sqrt(t(N-t)) it exceeds 1 and no outcome separates t from t +- 1.
print("\nresolution floor 2 pi sqrt(L-1)/L = 1 and = 1/2:")
for name, rhs in (("res_breakeven", sp.Integer(1)), ("res_factor2", sp.Rational(1, 2))):
    quad = sp.expand(rhs**2 * L**2 - 4 * pi**2 * (L - 1))
    roots = sp.solve(sp.Eq(quad, 0), L)
    big = max(roots, key=lambda r: sp.N(r))
    print(f"  {name}: 0 = {quad};  L = {sp.N(big,10)}  log10 p = {sp.N(big/sp.log(10),10)}")
