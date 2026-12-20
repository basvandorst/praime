# W9b LAWS_3 (registered 2026-12-17 after LAWS_2 evaluation, BEFORE computing any q=16, 25, 27 data)
Observation used: G_q (packing) == Boeckle-Thakur L(k) = min_{0<=i<r} floor(l(p^i k)/(q-1)) (l = base-q digit sum,
p^i k taken mod N), 0 differences over all k for 10 (q, d) pairs (cmpBT.py). So C2/E2 bound = BT's degree bound.
TWIST POLYGON TP(j) (new, derived from theory before data): k = N - j, a_i = floor(l(p^i k mod N)/(q-1)) - [even],
i = 0..r-1; TP has deg roots with slopes s_m = (1/r) #{i : m > a_i}, m = 1..deg (Minkowski average of the r
"prime-like" 0/1 polygons of the Frobenius twists). Proven consistent with C1 (sum law) and with a, b of LAWS_1/2
(#0 = min a_i, #1 = deg - max a_i). For r = 2 TP == HP of LAWS_1/2; for r = 3 TP is forced by C1 + E6.
For r = 4 (q = 16) TP makes a genuinely new prediction (multiplicities of 1/4, 1/2, 3/4 are not forced by C1).
F1 q=16, d=2 and d=3, all monic irreducible P: every (P, orbit) with counts attained (#0 == a, #1 == b) has NP == TP.
F2 q=16 d=3: counts attained for >= 90% of (P, orbit) pairs; sum law and Hodge bound 100%.
F3 q=25 d=3 and q=27 d=3 (first 150 irreducible P in the engine's enumeration order each): attained => NP == TP (100%);
   sum law and bound 100%.
F4 (consistency, post-hoc data) q=4 d=6, q=8 d=4, q=9 d=4: attained => NP == TP (100%).
Candidates: 1 new formula (TP); no alternatives tried.
