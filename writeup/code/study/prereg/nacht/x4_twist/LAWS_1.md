# X4 LAWS_1 (registered 2026-12-17, BEFORE computing any of the fresh data below)
Theory: PROOF.md (Theorem 1 NP >= TP via Katz-Mazur Newton-above-Hodge on the chi-parts of H^1_cris of the Carlitz
cyclotomic curve; Hodge numbers h_i = a(p^i k), a(m) = ceil(l(m)/(q-1)) - 1, from the Kummer model
y^N = prod (t - theta^{q^i})^{q^{-i}} and Bouw's signature formula). Calibration (post hoc, before this file) used only
existing W9b files (l5_*, train_*, test_*): census.py, byosz.py, model.py, pfail.py.
Notation: T_p(n) = sum_i max(0, n - h_i) (v_p units); vertices of TP = distinct h_i in (0, deg); "counts attained" =
#slope0 == min h_i and #slope1 == deg - max h_i; e(j) = size of the orbit of j under multiplication by q mod N;
c(j) = number of TP vertices, counted once per {x, deg - x} pair when the p-orbit of j contains N - j.

FRESH DATA (engine eng.c = W9b engine + offset argument; P = every s-th monic irreducible in enumeration order starting
at offset o; offsets drawn with random.Random(20261217).randrange(s) in the order listed):
  q=8  d=6  s=1700  o=170   (r=3)        q=27 d=4  s=11000 o=9240  (r=3)
  q=25 d=4  s=4800  o=2701  (r=2)        q=4  d=8  s=80    o=50    (r=2, d = p^3)
  q=9  d=5  s=59    o=3     (r=2)        q=11 d=4  s=5     o=2     (prime)
  q=13 d=4  s=10    o=6     (prime)      q=3  d=10 s=60    o=11    (prime)
  q=5  d=7  s=100   o=95    (prime)      q=25 d=3  s=40    o=2, first 60 such P (for X4)
If a run cannot finish by 10:55 UTC it is truncated at a whole P and the truncation is reported (no other selection).

PASS/FAIL rules (each clause, each listed (q, d); a clause FAILS if any listed case violates it):
X1 (Theorem 1) NP on or above TP at every n, for 100% of (P, orbit).
X2 (Cor C2) NP == TP  <=>  v_p(L*_x) == T_p(x) at every vertex x of TP, for 100% of (P, orbit).
X3 (Cor C3) r <= 2 (all cases except q=8, 27): NP == TP <=> counts attained, 100%.
X4 (Cor C3 + W9b Theorem A, independent mod-p code in F_q[t]/P, no p-adic engine) q=25 d=3 sample:
   NP != TP  <=>  Z_P(N-j) == 0 or Z_P(j) == 0, Z_P(m) = sum over monic f of degree G_q(m) of f(theta)^m, 100%.
X5 (Cor C1) sum of slopes == (1/r) sum_i (deg - h_i), 100%.
X6 (Cor C4) q=8 d=6, q=27 d=4: counts attained => every slope strictly between 0 and 1 lies in [1/3, 2/3], 100%.
X7 (functional equation) for each P: NP == TP holds for orbit(j) iff it holds for orbit(N - j), 100%.
Density (predictions, not theorems):
D1 Norm characters (e(j) = 1, i.e. chi = chi0 o Norm_{F_Q/F_q}): failure probability 1/q per independent vertex
   condition. Predicted count pred1 = sum over (P, orbit) with e = 1 of 1 - (1 - 1/q)^c. PASS if 0.6 <= obs/pred1 <= 1.6
   in every case with pred1 >= 20 (cases with pred1 < 20 are reported, not judged).
D2 Generic orbits (e(j) = d): the fraction of (P, orbit) pairs with NP != TP is < 2% in every case.
D3 Overall: NP == TP for >= 97% of (P, orbit) pairs in every case.
D4 Interior vertices (r = 3 only matters): among all failures in q=8 d=6 and q=27 d=4 combined, at least one has counts
   attained (an interior-vertex failure), i.e. the slope-0/slope-1 counts do not characterize equality for r = 3.
Candidates: X1-X7 are consequences of PROOF.md (1 theory); D1 model chosen over p^{-osz} (calibration ratios 0.66-1.55
for q^{-e} vs 0.3-3 for p^{-osz}), 2 models tried; D2/D3 thresholds set from calibration maxima (1.9%, 98.5%).
