# X4 LAWS_2 (registered 2026-12-17 after evaluating LAWS_1, BEFORE computing the new engine data below and BEFORE running
# cm.py on any fresh file)
Theory: for q = p prime and a norm character chi_j = chi0 o Norm, j = c N/(q-1), 1 <= c <= q-2, L*(u, chi_j) is (up to
u -> -u) the chi0-part of the L-function of the superelliptic curve y^(q-1) = P(t) (PROOF.md density section). For q prime
TP = 0^h 1^(deg-h) has one vertex, and NP = TP iff the Hasse-Witt map is bijective on that eigenpart, i.e. (Cartier-Manin
for y^m = f, regular forms t^(a-1) dt / y^c, 1 <= a <= f(c) = ceil(d c/(q-1)) - 1):
   CM_c(P) = det [ coefficient of t^(p a' - a) in P(t)^c ]_{a, a' = 1..f(c)}   (mod p; empty matrix: det = 1).
Calibration (cm.py, post hoc, existing W9b files test_q7_d4, test_q5_d4, test_q3_d6): 3,506 norm-character pairs,
agreement 3,506/3,506, and CM_c != 0 <=> CM_{q-1-c} != 0 in all of them.
FRESH DATA: new engine runs (eng.c as in LAWS_1, offsets from random.Random(20261218).randrange(s)):
   q=17 d=4 s=400 o=197;  q=7 d=6 s=400 o=7;  q=19 d=3 s=5 o=4;  q=23 d=3 s=10 o=4.
   Also LAWS_1 fresh files q=11 d=4, q=13 d=4, q=3 d=10, q=5 d=7 (their per-pair norm-character outcomes were never
   inspected; only aggregate failure counts were seen in LAWS_1 D1).
M1 For every norm-character (P, j) in all eight files: NP == TP  <=>  CM_c(P) != 0 and CM_{q-1-c}(P) != 0. 100%.
M2 CM_c(P) != 0 <=> CM_{q-1-c}(P) != 0 for 100% of these (P, c) (duality).
M3 (LAWS_1 X1, X2, X3, X5, X7 re-run on the four new engine files) 100%.
M4 (density, D1 model) obs/pred1 in [0.6, 1.6] for each new engine file with pred1 >= 20.
Candidates: 1 criterion (classical Cartier-Manin), no alternatives tried.
