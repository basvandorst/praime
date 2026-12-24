# Exact closed form of the F_q[t] self-dual term at n = 7 (fork, 24 Dec 2026)

Inputs: Theorem 2 of KNOTS 9ee (Pi(7,7) = (q-1)W(4) - A(5) - A(6)); Pi(7,0..2) from the vanishing of degree-<=2 character sums; Pi(7,3) from the cubic moments
M_2..M_14 (Birch polynomials for M_2..M_8; M_10, M_12, M_14 fitted exactly on the 23 primes 5 <= q <= 97 with the Hecke traces tau = Tr T_q|S_12, a16 = Tr T_q|S_16 from pari_traces.json; `cubic_moments.out`, `fit_m12_m14.log`, `fit_m14.log`):

- M_10 = q(q-1)(q+1)(42q^5-42q^4-48q^3-27q^2-8q-1) - q(q-1) tau(q)   (11 primes held out)
- M_12 = q(q-1)(q+1)(132q^6-132q^5-165q^4-110q^3-44q^2-10q-1) - 11 q^2 (q-1) tau(q)   (9 held out)
- M_14 = q(q-1)(q+1)(429q^7-429q^6-572q^5-429q^4-208q^3-65q^2-12q-1) - 77 q^3 (q-1) tau(q) - q(q-1) a16(q)   (4 held out)

(Catalan leading coefficients 42, 132, 429.) With 7 S_g(7) = -(a^7 - 7qa^5 + 14q^2a^3 - 7q^3 a) + a over squarefree cubics (sign of the prime-power term: +a, i.e. the polynomial is a^7 - 7qa^5 + 14q^2a^3 - (7q^3+1)a), Pi(7,3) = (1/49) sum P(a)^2 - q^2(q-1) I_7, Pi(7,4) = q Pi(7,3).
Pi(7,5) = H_7/49 - q^4(q-1) I_7 and Pi(7,6) = H6_7/49 - q^5(q-1) I_7 with H_7, H6_7 the closed genus-2 sums of FQ_QUADRATIC Results F and I (tau, a16, a18, t14+, t16+).

## Result (`pi77_exact.py`, `pi77_exact.log`; no free parameter; exact at q = 3, 5, 7, 11, 13, 17 for Pi(7,3), Pi(7,5), Pi(7,6), Pi(7,7) separately)

49 Pi(7,7) = -q^14 + 3q^13 + 4q^11 - 2q^10 + 4q^8 + q^7 - q^5 - q^4 - 7q + (q^6 - q^4) tau(q) + 2q(q^2 - 1) a18(q)

f(7;q) = 1 + ku = (2q^11 + 6q^9 - 2q^8 + 6q^7 + 2q^5 + 7q^4 + q^3 + 6q^2 + q + 7 + q^4 tau(q) + 2q a18(q)) / ((q-1)(q^2-q+1)(q^2+q+1)(q^7-q-7))

- Smooth part: f = 2/q + 2/q^2 + 6/q^3 + 4/q^4 + 4/q^5 + O(q^-6).  (n = 3: 2/q + 2/q^2 + 5/q^3; n = 5: 2/q + 2/q^2 + 4/q^3.)
- Modular part: tau(q)/q^8 (1 + O(1/q)) + 2 a18(q)/q^11 (1 + O(1/q)) (denominator degree 12), both O(q^{-5/2}) by Deligne. (Powers corrected after referee; an earlier line had q^9, q^12, q^{-7/2}.) a16, t14+, t16+ cancel exactly between the cubic part (a16), and the quintic/sextic parts (t14+, t16+ cancel in the combination A(5) + A(6), i.e. H6_7 - q H_7 against ... ; a16 from M_14 against the genus-2 a16).
- q f(7;q) -> 2: 2.136 (19), 2.088 (23), 2.047 (31), 2.034 (59), 2.021 (97), 2.016 (113).

Caveat: the cubic moment formulas use the x-shift equivalence of monic cubics with the (A,B) family (q >= 5); the assembled Pi(7,7) nevertheless equals the enumerated 11760 at q = 3.
