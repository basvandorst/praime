# F_q[t] self-dual pair term at n = 5: exact closed form (fork report, 24 Dec 2026)

Setting (as in fq_selfdual.py / fq_recursion.py): irreducible monic f, f' of degree n = 5; squarefree monic moduli g of degree d; Pi(n,d) = sum_g [S_g(n)^2 - I_n(g)], S_g(n) = sum_f (f/g). Recursion (functional equation, verified 10/10 in fq_recursion_q*.log):
Pi(5,5) = (q-1) W(2) - A(3) - A(4), A(3) = Pi(5,3) + q Pi(5,1), A(4) = Pi(5,4) + q Pi(5,2) + q^2 Pi(5,0), W(2) = (1+q) Pi(5,0) + Pi(5,1) + Pi(5,2), Pi(5,0) = I^2 - I, Pi(5,1) = -qI, Pi(5,2) = -(q^2-q) I, I = I_5 = (q^5-q)/5.

Inputs, all exact for prime q >= 5:
1. Elliptic traces. For cubic and quartic squarefree g, 5 S_g(5) = -a^5 + 5q a^3 - (5q^2-1) a with a the Frobenius trace of y^2 = g (explicit formula with the prime-power term; checked against enumeration at q = 3, 5).
2. Moments over squarefree monic cubics M_{2k} = sum a^{2k} (q^3 - q^2 cubics = q * nonsingular (A,B)): Birch polynomials
   M_2 = q(q-1)^2(q+1), M_4 = q(q-1)(q+1)(2q^2-2q-1), M_6 = q(q-1)(q+1)(5q^3-5q^2-4q-1), M_8 = q(q-1)(q+1)(14q^4-14q^3-14q^2-6q-1)  (fits with 5-8 primes held out),
   M_10 = q(q-1)(q+1)(42q^5-42q^4-48q^3-27q^2-8q-1) - q(q-1) tau(q)  (DERIVED from the weight-12 identity sum_(A,B) P_12(a) = -(q-1)(tau(q)+1), P_12 = p^5 U_10(a/2 sqrt p); identity checked for q = 5..59 in cheb_test.log; M_10 checked on 23 primes 5..97, m10_closed.log). Earlier fits failed because the tau term carries the factor q(q-1), not a constant.
3. Quartic family: Q_{2k} = q M_{2k} for 2k = 2..10, exactly, on 16 primes 5..61 (quartic_moments.out); hence Pi(5,4) = q Pi(5,3).

Results (q >= 5 prime; also correct at q = 3 for Pi(5,5): 480):
$$\Pi(5,3) = -\frac{q^2(q-1)(q+1)(3q^4-3q^3+3q^2-3q-1)}{25} - \frac{q(q-1)}{25}\tau(q), \qquad \Pi(5,4) = q\,\Pi(5,3),$$
$$\Pi(5,5) = -\frac{q(q-1)(q+1)(q^7-3q^6+q^5-5q^4-q^3-6q^2-5)}{25} + \frac{q(q-1)(q+1)}{25}\tau(q).$$
Kernel units ku = Pi(5,5) q^5 / ((q-1) q^4 I_5 (I_5-1)) = A(q) + B(q) tau(q), f = 1 + ku:
$$1 + A(q) = \frac{(q+1)(2q^6-2q^5+6q^4-6q^3+8q^2-4q+5)}{(q-1)(q^2+1)(q^5-q-5)}, \qquad B(q) = \frac{q}{(q-1)(q^2+1)(q^5-q-5)}.$$
Large q: f = 2/q + 2/q^2 + 4/q^3 + O(q^-4) + B(q) tau(q), B tau = O(q^{-3/2}) (B ~ q^{-7}, |tau| <= 2 q^{11/2}). The observed q f ~ 2.0-2.6 with +-10 % wobble is the tau term; the smooth part is exactly 2/q + 2/q^2 + ...  So in F_q[t] at n = 5 the self-dual deviation from the plateau is a 2/q effect with a Ramanujan-tau modulation of relative order q^{-1/2}.

Checks: Pi(5,3), Pi(5,4), Pi(5,5) formulas agree with direct enumeration for all 13 primes 5..47 (n5_final2.log); M_10 on 23 primes; Q_2k = q M_2k on 16 primes; the recursion itself on q = 3, 5, 7 and n = 3..7.
Files: m10_more.py/.out, ab_family.py/.log, cheb_test.py/.log, m10_closed.py/.log, quartic_moments.py/.out, n5_final2.py/.log, n5_final3.log.
Failed/skipped: nothing failed after the tau-coefficient structure was found; q = 3 excluded from the cubic-family argument (no shift to short Weierstrass form) but the final Pi(5,5) formula happens to hold there too.
