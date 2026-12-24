# z_cores4: the local Hardy–Littlewood cross-core model at fourth order vs the exact restricted cumulants of the Legendre column at k ~ p

Fork hand-off, 24 Dec 2026, 21:20–22:10 UTC. Scratch only; no git, no repo edits. Files: `exact_cores.py` (exact restricted moments per
class), `local_model.py` (Monte Carlo local model), `exact_A.*`, `exact_C.*`, `model_{A,C}_k*_p*.{json,log}`, `predict_table.txt`, `pred_C.json`,
`PREDICTION.txt` (+ `PREDICTION.sha`, registered 21:55:59 UTC before any Legendre symbol of the fresh cell), `verdict.py`, `verdict.log`.

## Definitions (exact)

Cell primes p = 1 mod 4 (classes p mod 8), odd squarefree k with r = k/x_c in [0.9, 1.1] (classes k mod 8). Shift core c = squarefree part of |p - k|.
S_C(k) = sum over primes with core c <= C of (p/k); P_C(k) its count; P(k) the full class count. V_C = E_k[(S_C^2 - P_C)/P],
R4_C = E_k[D4_C]/P^2 - 3 V_C^2 with the referee's D4 (sum over four distinct primes). C = 1, 2, 3, 5, 10, 20, 30, 50, 70, 100, 150, 210, all.
Errors: 16-group prime bootstrap (se_p) and 8-way random k-split (se_k).

## The model (derived)

For k = 1 mod 4: S(k) = sum_c (c/k) n_c(k), (c/k) = (2/k)^{v2(c)} prod_{q | c_odd} (k/q) [reciprocity], and the HL count of primes k + s c m^2
(m even; m = 0 mod 4 or 2 mod 4 by the class (k mod 8, p mod 8)) is n_c^s(k) = Nbar_c^s(k) prod_q F_q with F_q = 1 - (-sc/q)(k/q)/(q-1) for
q not | c, q/(q-1) for q | c and q not | k, 0 for q | c and q | k. The n-th order family average factorises over q:
E_q(c_1..c_n; s_1..s_n) = 1[e_q = 0]/(q+1) + (q/(q+1)) (q/(q-1))^{e_q} x [E(x) if e_q even, -O(x) if e_q odd], e_q = #{i : q | c_i},
x_i = (-s_i c_i/q)/(q-1) for the non-divisible cores, E/O the even/odd elementary symmetric sums of the x_i. For n = 2 this is 10c's E_q.
Instead of summing the 4-fold series we sample the symbols (k/q) (q <= 3000; 0 with probability 1/(q+1), else +-1) and the position in the band,
form S_m(k) = sum_c (c/k) n_c(k) exactly, and use the Poisson identities given k: E[S^2 - P] = S_m^2, E[D4] = S_m^4 (M = 4e5 draws per class).
No fitted parameter; the sizes Nbar come from the PNT with the cell's window geometry.

## Training cell [300000, 400000) (computed)

Second order: the model reproduces 10c (own_1 0.321 vs 0.318; cumulative over cores <= 210: 1.64 vs 1.45 exact).
Fourth order, exact restricted R4_C vs model (pooled k = 1 mod 4, all p): C = 1: -0.172 / -0.169; 3: -0.380 / -0.380; 10: +0.636 / +0.675;
30: +3.04 / +3.34; 100: +7.25 / +10.24; 210: +9.49 / +18.75; full column +0.500. Per class at C = 10: (k1,p1) -2.22 / -2.29; (k5,p1) -0.016 /
-0.017; (k1,p5) -0.018 / -0.017; (k5,p5) -0.038 / -0.035. The model is exact to 2-8 % for C <= 10 in every class, including the negative
values and the 2-adic hierarchy, and overshoots progressively above C ~ 30 (ratio exact/model 0.43-0.75 at C = 210; for (k5,p5) the tiny
negative values are matched throughout). The exact restricted R4_C DIVERGES in C (9.5 at C = 210 against 0.50 for the full column, 19x): the
full fourth cumulant is the small difference between the smooth-core part and the rough remainder, exactly as the variance (10c).

Hypotheses H_sq / H_lin for the ratio full/model(210): the second-order ratios V_full/V_mod(210) are 0.37 (k1,p1), 0.16 (k5,p1), 0.22 (pooled);
the fourth-order ratios 0.033, 0.29, 0.027. Neither H_sq (0.14, 0.026, 0.047) nor H_lin holds across classes. Registered as such.

## Fresh cell [600000, 750000) (registered 21:55:59 UTC, then computed): 64 of 80 checks

- (A) PURE MODEL, R4_C at C <= 10, five classes: **25/25**, worst deviation 6.0 % (median 2 %). E.g. (k1,p1) C = 10: -1.849 (se_k 0.067) vs -1.887;
  pooled C = 10: +0.548 vs +0.574; (k5,p5) C = 10: -0.0319 vs -0.0319.
- (B) PURE MODEL, V_C at C <= 10: **22/25** (the three fails are (k5,p5) at 11-12 % against the 10 % bound; all other classes 2-6 %).
- (C) ratio transfer at C = 30, 100, 210: **9/14**; the five fails are all at C = 210 or (k1,p5) C = 100, where the exact value is 20-38 % ABOVE
  rho_A x model: the overshoot of the local model shrinks with x (exact/model at C = 210 for (k1,p1): 0.43 at A, 0.54 at C).
- (D) full column via rho_full x model(210): **2/8**. The full R4 at this cell is (k1,p1) +1.87 +- 0.23, (k5,p1) +0.46 +- 0.07, (k1,p5) -0.15 +- 0.04,
  (k5,p5) -0.05 +- 0.04, pooled +0.72 +- 0.09 (training 0.78, 0.31, 0.01, -0.14, 0.50; cell B of z_harper 0.75, 0.39, -0.05, -0.18, 0.42).
  Class order (1,1) > (5,1) > (5,5) > (1,5): the last two swapped, so the order clause fails.
- (E) **0/2**: R4_full/R4_mod(210) = 0.092 for (k1,p1) (registered 0.015-0.07) and 0.51 for (k5,p1) (registered 0.15-0.45).
- (F) divergence: **6/6** (monotone growth from C = 30 to 210 in four classes; R4_210/|R4_full| = 5.9 and 13.6).
Refutation clause (any (A) check off by > 30 %): not triggered.

## Reading

1. The fourth-order local Hardy–Littlewood model is RIGHT where it is local: for shifts with cores <= 10 it predicts the fourth cumulant of the
   Legendre column to a few percent in every (k mod 8, p mod 8) class at a fresh cell with no fitted number, including the negative values
   (c = 1, 2 alone give a NEGATIVE connected four-point part: a deterministic +1 family is sub-Gaussian) and the 2-adic hierarchy at small C.
   (derived; registered 25/25)
2. It fails to give the full-column R4 for the same reason the second-order model fails to give V: the restricted series diverges in C
   (exact and model alike) and the full value is a cancellation against the rough shifts, which the local factorisation over q does not
   see. The cancellation is NOT a fixed fraction (H_sq, H_lin and the per-class rho_full all fail at the fresh cell): the full R4 moves between
   cells (0.78, 0.75, 1.87 for (k1,p1)) while the small-core cumulants transfer to 2-6 %. (computed; registered fails)
3. A symmetry the exact data break: the model is exactly symmetric under (k5,p1) <-> (k1,p5) (odd cores only, no (2/k) enters), and the exact
   restricted values agree at C <= 30 (0.090 vs 0.084) but separate at C >= 50 (0.82 vs 0.38 at C = 210, 2.2x; same at training) and have
   opposite signs in the full column (+0.46 vs -0.15). The (k5,p1)/(k1,p5) split of 9yy is therefore non-local (long shifts / dual side). (computed)
4. What the fourth order adds to 10c: the HL cross-core structure holds at the level of the whole distribution of the column, not only its
   variance, for the smooth shifts; the Harper-type overshoot of z_harper (40-230x) is reduced to 1x at C <= 10 and to ~2x at C = 210 by the
   count–symbol couplings; the remaining factor and the full-column value are the dual side.

Labels: model derivation derived; small-core agreement registered (A 25/25, B 22/25, F 6/6); ratio-transfer and full-column clauses registered
fails (C 9/14, D 2/8, E 0/2). Not done: a Monte Carlo error on the model at C = 210 is 1-2 % (chunk scatter); the k-split error of the exact
restricted R4 at C = 210 (0.3) understates the heavy-tail scatter between cells.
