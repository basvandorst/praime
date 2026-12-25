# gapH43 report (fork; loops 427-431; 12:40-12:52 UTC, 25 Dec 2026; scratch only, no git)

Question: make the affine symmetry of F_q[t] windows exact; count orbits; is PP constant on orbits; explain h35's
observation (ii) (spec C and D identical for all 8 zeta at r = 12, 18, not at r = 6); dictionary line for Z.

Results (labels in brackets; details in DERIVATION.md):

1. Coefficient rule under x -> lam x + a, char 2, n = 6 [proved, checked symbolically]:
   c1 -> c1/lam, c2 -> (a^2 + c1 a + c2)/lam^2, c3 -> c3/lam^3; for lam = 1, a = 1, c1 = 1:
   (c3, c4, c5) -> (c3, c4 + c3 + 1, c5 + c3 + 1).
2. Orbits on two prescribed coefficients: exactly 3 for every r, invariant "c1 = 0 / Tr(c2/c1^2) = 0 / = 1"
   (Artin-Schreier) [proved; Burnside + enumeration at r = 3, 4, 5].
3. Orbits on three coefficients: 2Q + 1 + gcd(3, Q-1) [derived; r = 3, 4 matched; r = 5 registered -> 66, matched].
   Orbits on five coefficients (the h35 windows): Q^3 + Q^2 + (Q^3 + (g3+g5) Q + Q - 2 - g3 - g5)/(Q-1),
   g3 = gcd(3,Q-1) - 1, g5 = gcd(5,Q-1) - 1 [derived, formula registered at 12:48:41 UTC; enumeration r = 2, 3, 4:
   104, 650, 4632 = formula]. My hand evaluations next to the registered formula (44, 4630) were arithmetic slips;
   the formula itself is what was registered and what matched. Spec C and D have free orbits and never meet F_2^5
   (r = 4, 6, 8, full enumeration): the exact form of "generic windows never".
4. PP (and N) constant on orbits [proved: the action is a type-preserving bijection of windows; 13 random windows at
   r = 3, 4, 5, 0 mismatches]. Values for the two-coefficient windows [c1 = 0 row derived by inclusion-exclusion on
   traces; the split between the two c1 != 0 classes computed at r = 3, 4 and confirmed out of sample at r = 5]:
   irreducible sextics = (Q^4 - Q^2)/6 for c1 = 0 and for one Tr-class, + (Q^2 - 1)/3 for the class containing the
   cube of x^2 + x + c2 + 1; so PP(c1 = 0) = PP(cube class) = (Q^4 - Q^2)/6 + (Q^2 - 1)/3 + 1 and
   PP(other class) = (Q^4 - Q^2)/6, exact at r = 3, 4, 5. The split is a trace-and-subtrace count
   (Kuz'min 1991 / Cattell et al. 2003 type; literature recalled, not verified).
5. Observation (ii) is an ARTEFACT [refuted]: PARI's ffgen(2^r) is not primitive at r = 4, 8, 10, 12, 16, 18
   (orders 5, 85, 11, 13, 21845, 19), so h35's zeta = ffgen^((Q-1)/3) was 1 there and all "8 choices" coincided.
   Consequences for h35: the stored d = 2 sequences of spec C and D are corrupted at j = 2, 4, 5, 6, 8, 9 (they are
   the F_2 windows x^6+x^5+x+c and x^6+x^3+x+c there); corrected sequences to j = 9 in seq_d2_corrected.json
   (C: PP = 1, 2, 15, 48, 161, 726, 2773, 10832, 43803; D: 0, 4, 15, 48, 155, 690, 2653, 11136, 43029); Berlekamp-
   Massey still finds no recurrence of order <= 4 in 9 terms (B >= 5 stands, on the right data). Spec A's 3/3 at
   j = 7, 8, 9: j = 8, 9 had zeta = 1 too, so only j = 7 was a genuine test of the affine-equivalence claim; the claim
   itself is proved here (lam^5 = zeta solvable for zeta of order 3), so nothing is lost.
   A per-order table at r = 12 with a true primitive root (zorders_r12.txt) shows C and D differ for every order
   of zeta, as expected.
6. Dictionary: F_q[t] windows carry AGL(1, F_Q) (order Q(Q-1)), which folds Q^5 windows into ~Q^3 orbits, makes PP a
   function of the orbit (two closed forms when two coefficients are fixed) and is the mechanism of the field-of-
   definition law; Z has no automorphism, every window is its own case, no base change. An asset Z lacks, not a
   transferable obstacle.

Score suggestion: +0 for the gap goal (the symmetry is function-field only); the artefact finding corrects h35's data
(section 67 should note it). Files: DERIVATION.md, PREDICTION.txt, PREDICTION.sha, lib29.py (copy of h35's),
zorders.py, zorders_r6.txt, zorders_r12.txt, orbits.py, orbits_r3.txt, orbits_r4.txt, orbits_r5.txt, orbits3.py,
orbits3.txt, orbits5.py, orbits5.txt, orbits5_r4.txt, irr_orbits.py, irr_orbits.txt, ffgen_check.py, ffgen_check.txt,
seq_d2_corrected.json, specC_orbit.py, specC_orbit.txt. Clock 12:52 UTC.
