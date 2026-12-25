import sympy as sp
lam, ph, t = sp.symbols('lambda phi t', positive=True)
# I_[0,8] = int lam^(-1/3) P_edge(lam) dlam with h73's piecewise formula; pieces of lam: [0,2],[2,8/3],[8/3,4],[4,8]
# phi >= lam/8 part: int_{lam/8}^{min(lam/2,1)} (2 sqrt(2 phi/lam) - 1) dphi + (1 - min(lam/2,1))^+
# phi < lam/8 part: (lam/8) int_0^1 (1 - sqrt t) min(sqrt(t + 8/lam) - 1, 1) dt, kink t = 4 - 8/lam
W = 2*sp.sqrt(2*ph/lam)
def head(lam_hi_is_1):
    pass
# lam in [2, 8]: lam/2 >= 1 so head = int_{lam/8}^1 (W - 1) dphi
H = sp.integrate(W - 1, (ph, lam/8, 1))
# tail part: for lam <= 8/3: sqrt(t+8/lam)-1 >= 1 for all t? sqrt(t+8/lam) >= sqrt(8/lam) >= sqrt 3 >1 ... min(...,1): sqrt(t+8/lam)-1 <= 1 iff t <= 4-8/lam; for lam <= 8/3, 4-8/lam <= 1
g1 = (1 - sp.sqrt(t))*(sp.sqrt(t + 8/lam) - 1); g2 = (1 - sp.sqrt(t))
tk = 4 - 8/lam
T_a = lam/8*(sp.integrate(g1, (t, 0, tk)) + sp.integrate(g2, (t, tk, 1)))   # valid when 0<=tk<=1: lam in [2, 8/3]
T_b = lam/8*sp.integrate(g1, (t, 0, 1))                                      # valid when tk >= 1: lam >= 8/3
Pa = sp.simplify(H + T_a); Pb = sp.simplify(H + T_b)
print("P on [2,8/3]:", Pa); print("P on [8/3,8]:", Pb)
I_a = sp.integrate(lam**sp.Rational(-1,3)*Pa, (lam, 2, sp.Rational(8,3)))
I_b = sp.integrate(lam**sp.Rational(-1,3)*Pb, (lam, sp.Rational(8,3), 8))
print("I_[2,8/3] =", sp.simplify(I_a), sp.N(I_a, 25))
print("I_[8/3,8] =", sp.simplify(I_b), sp.N(I_b, 25))
print("sum", sp.N(I_a + I_b, 25), "target 0.67888376172744073723186")
