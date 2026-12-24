# F_q[t] off-diagonal self-dual values: derived from the Sp(4) branching + genus-2 dictionary, registered 8/8 (fq_offsd fork, 24 Dec 2026)

Object: Pi(n,n';d) = sum_{g in H_d} S_g(n) S_g(n') at the self-dual degree d = (n+n')/2; kernel units ku = Pi q^{(n+n')/2}/(#H_d I_n I_n'), f = ku + 1.
Route: n S_g(n) = tr^1 - tr^n (exact identity), tr U^k tr U^l decomposed into irreducible Sp(4) (d = 5, 6) resp. SU(2) (d = 4) characters
(`predict2.py`, highest-weight peeling), local-system sums E_lambda(q) from the genus-2 dictionary (quintic: h7_closed.E_closed; sextic: Result H,
E6 = q(q^2-1)[Petersen - A_{1,1}] - E5), Hecke traces of levels 1, 2, the s[5,1] Siegel forms, T_{q^2} traces (p_12 = tau^2 - q^11 where missing).

Theorem (G = 1; Theorem D + Clebsch-Gordan, all S_k with k in {4,8,10} zero):  tr U^3 tr U^5 = chi_8 - chi_6 + chi_2 - chi_0 in SU(2) gives
  15 Pi(3,5;4)/#H_4 = q(1 - q^-2) - q^3(q^-2 - q^-4) + q^2(1 + q^-3) - q^4(1 + q^-2 - q^-4 + q^-5) = 1 - q^4,
  so Pi(3,5;4) = -(q-1) q^3 (q^4 - 1)/15 and ku = -q^2/(q^2-1), f = -1/(q^2-1) exactly (no 1/q term, no Hecke term). Checked q = 3,5,7,11,13.
Smooth parts (`tate_series.log`, interpolated on 16 primes, held out on 4):
  ku_Tate(3,7;5) = -q^4/((q-1)^2 (q^2+q+1)) = -1 - 1/q - 1/q^2 - 2/q^3 - ...   (Hecke: tau(q) via (4,4), (3,3); Siegel via (9,1), (7,3), (6,4))
  ku_Tate(5,7;6) = -q^3 (q^3+q+1)/((q^2-1)(q^4+q^2+1)) = -1 - 1/q^2 - 1/q^3 - 1/q^6.
Validation before registration: q = 3 and q = 5 (not a dictionary prime), both pairs, exact (`predict2.log`).
Registered (`PREDICTION.txt`, sha256 inside) then enumerated (`offsd.py`, point counts + Newton + FE; `test_q7_11_13.log`): 8/8 exact integers:
  Pi(3,5;4): q=7 -329280, q=11 -12990560, q=13 -50197056;  Pi(3,7;5): q=7 -13483008, q=11 -1192224000, q=13 -6588900864;
  Pi(5,7;6): q=7 -345207744, q=11 -82365048480.  Kernel units: -49/48, -121/120, -169/168; -154/129, -2258/2109, -31426/28731; -66591/65360, -15599441/15437880.
Reading (the F_q[t] twin of KNOTS 9uu): off the diagonal the self-dual deviation is negative and small: exactly -1/(q^2-1) for (3,5), -1/q^2 + ... for (5,7),
but -1/q + ... for (3,7); the diagonal has +2/q. So the near-field excess needs n = n' (k ~ p ~ p'), and the off-diagonal field is a different, smaller,
sign-flipped object, fully determined by the dictionary. Not done: a formula for the leading power as a function of (n, n'); (5,7;6) at q = 13 (4.8M polynomials).
Files: offsd.py, predict2.py (derivation + predictions), tate_series.py, PREDICTION.txt, logs val_q3_*.log, val_q5_35.log, train_q5_*.log, predict2.log, test_q7_11_13.log, tate_series.log.
