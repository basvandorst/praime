# X4 LAWS_3 (registered 2026-12-17, BEFORE running cmq.py on any fresh file; the norm-character per-pair outcomes of the
# LAWS_1 fresh files below were never inspected, only aggregate D1 counts)
Criterion (Cartier composite on the superelliptic curve y^(q-1) = P(t), q = p^r, norm character j = c N/(q-1)):
pieces b in Z/(q-1), regular forms t^(a-1) dt / y^b, 1 <= a <= f(b) = ceil(d b/(q-1)) - 1. The Cartier operator maps
piece b to piece b' (p b' == b mod q-1, 1 <= b' <= q-2) with matrix entries (coefficient of t^(p a' - a) in P^s)^(1/p),
s = (p b' - b)/(q-1); Phi_b = composite of r steps (F_q-linear on piece b). CRIT(P, c) := for b in {c, q-1-c}:
stable rank of Phi_b (rank of Phi_b^f(b)) == min over the r pieces of the orbit of f.
Code: cmq.py mode "stable" (F_q arithmetic = W9b engine's field tables, P encoded as in the engine).
Calibration (post hoc, existing W9b files): train_q9_d3 960/960, test_q4_d5 204/204, test_q7_d4 2940/2940,
fresh_q8_d4 2016/2016 agree; l5_q8_d5 (r = 3): 112/132, the 20 disagreements are interior-vertex failures (counts
attained, NP != TP). Exploratory variant (all iterated Cartier ranks maximal) also misses them (not registered).
FRESH TEST: LAWS_1 files fresh_q9_d5, fresh_q25_d3, fresh_q25_d4, fresh_q4_d8 (r = 2), fresh_q8_d6, fresh_q27_d4 (r = 3).
N1 r = 2: for every norm-character (P, j): NP == TP <=> CRIT(P, c). 100%.
N2 r = 3: for every norm-character (P, j): CRIT(P, c) <=> counts attained (#0 == min h, #1 == deg - max h). 100%.
Candidates: 1 criterion (stable mode) registered; 1 variant tried on calibration and rejected.
