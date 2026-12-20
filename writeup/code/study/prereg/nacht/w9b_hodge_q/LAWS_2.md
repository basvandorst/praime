# W9b LAWS_2 (registered 2026-12-17 after evaluating LAWS_1, BEFORE computing any data listed below)
Literature note (Shiomi 2013; Boeckle-Thakur 2017) received before LAWS_1 and this file.
Engine generalised to q = 8 (F2[x]/(x^3+x+1)) and q = 9 (F3[x]/(x^2+1)); Jacobi/Stickelberger check 0 mismatches.
G_q is now the general packing number (lawg.py: Gg): units of weight p^(e mod r) from the base-p digits; G = max number of
disjoint unit groups with weight sum a positive multiple of q-1 (agrees with the specific formulas for q=2,3,4,5,7: 0
mismatches on all m). a = G_q(N-j) - [even], b = G_q(j) - [even]. "Counts attained" = #slope0 == a and #slope1 == b.
Extra training declared and used for this file: q=8 d=2,3 and q=9 d=2,3 (train_q8_*, train_q9_*); q=9 d=3 has 19 j-classes
where 24 of 240 P miss the counts; q=8 d=3 none; middle slopes when attained: q=9 always 1/2, q=8 single 1/3 or 2/3.
Post-hoc on existing q=4 data (d<=5): counts attained => all middle slopes 1/2 (23,808/23,808).

FRESH TEST SET (not computed yet): q=3 d=8; q=4 d=6; q=5 d=5; q=8 d=4; q=9 d=4. All monic irreducible P.
E1 Sum law (LAWS_1 C1 formula, s over rd base-p digits, odd correction s over r digits of j mod (q-1)): 100% of (P, orbit).
E2 Hodge bound with general G_q: #slope0 <= a and #slope1 <= b for 100% of (P, orbit).
E3 Generic attainment: counts attained for >= 95% of (P, orbit) pairs in each fresh (q, d).
E4 q=4 d=6: counts attained => every middle slope is exactly 1/2 (100%).
E5 q=9 d=4: counts attained => every middle slope is exactly 1/2 (100%).
E6 q=8 d=4: counts attained => every middle slope lies in {1/3, 2/3} (100%).
E7 q prime (q=3 d=8, q=5 d=5): NP == HP (0^a 1^b) for >= 98% of (P, orbit) pairs, and the quadratic character
   (j = N/2) misses HP for at least one P in each.
E8 Independent mod-p criterion (new Python code in F_q[t]/P, no p-adic engine): for q=3 d=5, q=4 d=4, q=5 d=4, q=7 d=3,
   q=9 d=3 the set of (P, j) missing the counts equals exactly the set where
   Z_P(k) = sum over monic f of degree G_q(k) of (f mod P)^k vanishes for k = N-j or k = j.
Candidates: 8 clauses; G_q general formula = 1 candidate (no alternatives tried); middle-slope rules fitted on training.
