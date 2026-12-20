# W10a LAWS_1: third cumulant of class counts mod a prime m (F2[t]), registered 2026-12-17 before any D >= 15 observation

## Files opened before this registration (read-only, by path)
- nacht/NIGHT.md (W6b and W8b entries, lines 96-110 and 153-174)
- nacht/w8b_linnik/LAWS_2.md, predict2.py, skew.py, analyze.py (head), linnik2.c (lines 1-175: sieve, model(), process() start)
- nacht/w8b_linnik/train/irr_12.txt (D = 12 observed, one line printed for a format check; then ST column used)
- nacht/w8b_linnik/pred/model_13..17.txt.gz (MODEL-ONLY files: ST means; their obs columns are placeholders 32767)
- nacht/w8b_linnik/pred/predictions2.txt (W8b's registered predictions for D = 17, 18)
- NOT opened: test/ (comp_*, irr_*, evaluation_LAWS_1.txt), test2/, test3/, train2/irr_15|16.
- Known to me from the task prompt (not from files): observed ST deficits at j = 5 of 11.3, 9.3, 7.0, 5.8, 4.6, 3.9 percent
  for D = 13..18. So every j = 5 clause below is NOT blind; j = 3, 4, 6 clauses and all cumulant clauses are blind.

## Training (my engine third.c, all prime moduli, D = 12, 13, 14; tr_12..14.txt; cum.py, fam.py)
Class counts T_n(a) = #primes of degree D..n in class a, over unit classes a that hold no prime of degree < D.
Third cumulant, D = 14, n = D + j (cumulative, averaged over moduli): j=4: 0.273 obs vs 0.205 binomial-matched vs
1.845 Poisson; j=5: 0.396 vs 0.240 vs 3.534; j=6: 0.515 vs 0.165 vs 6.74; j=7: 0.735 vs -0.037 vs 12.8.
Random-zero model (independent uniform zero phases per character): the oscillating part has third cumulant 0 (the only
zero shared by all characters, u = 1, is deterministic) -> predicts ~0: wrong. Poisson: 5-15x too big. Binomial: too small,
and goes negative once rho < 1/2. Per single degree N_k the excess is small (D=14 j=5: 0.328 vs 0.277): the excess is mostly
cross-degree. Within groups a mod Q3 (Q3 = product of all primes of degree <= 3, the ST local sieve), excess
eps_j = (k3_within - k3_bin(lambda, rho_within)) / lambda: j=4 .0295 .0259 .0231, j=5 .0561 .0455 .0421, j=6 .0669 .0553
.0520 (D = 12, 13, 14).
Effect on P(empty): ST is binomial-matched P0 = rho^(lambda/(1-rho)). Model F2: Binomial + independent Poisson with the
first three within-group cumulants matched (no free parameter). Model F4: P0 = P0_ST exp(-c eps lambda_eff), c = 0.722
fitted on D = 13, 14 at j = 4, 5. lambda_eff from ST's mean E: ln(E_ST/W) = lambda_eff ln(rho)/(1-rho).
Training closure of the ST deficit by F2: j=4: 58, 54, 57 percent; j=5: 63, 67, 66 percent (D = 12, 13, 14);
j=3: 56, 34, 31 percent; j=6: 40, 79, 55 percent.

## Extrapolation to D = 15..17 (predict.py, output predictions.txt, sha256 below)
rho_within linear in D (slope 13 -> 14); eps geometric in D: mid ratio eps14/eps13, lo ratio eps13/eps12, hi = eps14.

## Clauses (verdict data: W8b's observed E in test/irr_15.txt, test/irr_16.txt, test2/irr_17.txt vs W8b ST means;
## my engine for cumulants: D = 15 all moduli, D = 16 every 2nd, D = 17 every 4th prime modulus in integer order)
C1 (blind) Cumulative third cumulant (mean over moduli) exceeds binomial-matched and is below Poisson (= mean) at every
   j = 3..7, D = 15, 16, 17. Exceeds 0.2 at every j >= 4 (random-zero model refuted).
C2 (blind) Within-group excess eps_j lies in [0.85 lo, 1.10 hi]: D=15: j4 [.0173,.0254] j5 [.0290,.0463] j6 [.0366,.0572];
   D=16: j4 [.0151,.0254] j5 [.0235,.0463] j6 [.0303,.0572]; D=17: j4 [.0133,.0254] j5 [.0190,.0463] j6 [.0250,.0572].
   Point (mid): D15 .0205 .0389 .0488; D16 .0183 .0360 .0459; D17 .0163 .0332 .0431.
C3 (blind) Observed ST deficit d_j = 1 - E_obs/E_ST at j = 4: D=15 in [0.017, 0.033], D=16 in [0.013, 0.031],
   D=17 in [0.010, 0.030] (F4 lo..hi widened 0.7x / 1.15x). F4 points: .0250, .0212, .0181. F2 points: .0130 .0103 .0082.
C4 (j = 5, NOT blind) F2 deficit points .0503, .0416, .0346; F4 .0885, .0785, .0698.
C5 (main) F2 closes at least half of the ST gap (d_F2(mid)/d_obs >= 0.5) at j = 4 and j = 5 for D = 15, 16, 17
   (6 cells; predicted: all 6, closure 0.5-0.8); and F2 does not overshoot (closure < 1.05) in those 6 cells.
C6 (blind) j = 3: F2 closes less than half (closure < 0.5) for D = 15, 16, 17 (training trend 56, 34, 31 percent).
C7 (blind, soft) j = 6, D = 16, 17 (E_ST = 21.6, 70.1): observed deficit in [0.06, 0.30]; F2 closure >= 0.4.
709bd3b3ff648c71401f8682d920f37f4a472668f1f183ccab040d7be458bb32  third.c
73b408740a1a3a1d05e140244ff190664908ff8d5ee90423ceace458f3738dfc  cum.py
18cf5115dc183c839b81a6ceb99a705de1bd3de08a6009944245dd1c6f03e871  fam.py
ad8ea81c9df9b9dbb3e453172a530bd208e6161e653f9303fa1c801e0e2c1ca1  predict.py
046afd63b82359302ef891642c74c89eee85519f46a1c780667c21c54ced987e  predictions.txt
a7b1ae886b46d696e4240e5d3c34f71d178d55ce73ec3b78ff7a6b3af778d734  tr_12.txt
71acb9c1ae9903c1174d3e601dad2e0b64a15bb8ae1a48b43eae0755c3b85e80  tr_13.txt
fbd5dedd5a9590a03a44252a5e6a0b52c59a94d364301846f27645f83762d078  tr_14.txt
