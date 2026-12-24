# G = 1: Tate part of sum_{g cubic sqfree} chi_m(Frob_g) from the Birch/tau cubic moments; chi_m(Frob) = q^{m/2} U_m(a/(2 sqrt q)).
import sympy as sp
q, tau, a16 = sp.symbols('q tau a16')
M = {0: q**2*(q-1), 2: q*(q-1)**2*(q+1), 4: q*(q-1)*(q+1)*(2*q**2-2*q-1), 6: q*(q-1)*(q+1)*(5*q**3-5*q**2-4*q-1), 8: q*(q-1)*(q+1)*(14*q**4-14*q**3-14*q**2-6*q-1),
     10: q*(q-1)*(q+1)*(42*q**5-42*q**4-48*q**3-27*q**2-8*q-1) - q*(q-1)*tau,
     12: q*(q-1)*(q+1)*(132*q**6-132*q**5-165*q**4-110*q**3-44*q**2-10*q-1) - 11*q**2*(q-1)*tau,
     14: q*(q-1)*(q+1)*(429*q**7-429*q**6-572*q**5-429*q**4-208*q**3-65*q**2-12*q-1) - 77*q**3*(q-1)*tau - q*(q-1)*a16}
d = 3
for m in range(2, 15, 2):
    S = sum((-1)**k * sp.binomial(m-k, k) * q**k * M[m-2*k] for k in range(0, m//2+1))
    S = sp.expand(S); T = S.subs({tau: 0, a16: 0})
    print('m=%2d  Tate part of sum_g chi_m(Frob_g) = %s   (deg %d, bound d-1 = %d) ; normalised E[chi_m(Theta)]_Tate = %s' % (m, sp.factor(T), sp.degree(T, q), d-1, sp.series(sp.cancel(T/(M[0]*q**sp.Rational(m,2))).subs(q, 1/sp.Symbol('x')), sp.Symbol('x'), 0, 9).removeO()))
    print('      modular part:', sp.factor(S - T))
