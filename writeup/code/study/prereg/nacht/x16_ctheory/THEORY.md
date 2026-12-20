# X16 theory: where c comes from (2026-12-17)

Notation as in PREDICTIONS_x5.md: f = Lambda on odd n <= x, h and d even, w = w_h = x - h,
R(h) = sum_n f(n) f(n+h), E(h) = R(h) - S(h) w, D the exact diagonal, W1 = 2 sum_h S(h)^2 w,
Q(h,d) = sum_n f(n) f(n+h) f(n+d) f(n+d+h), so that sum_d Q(h,d) = R(h)^2 minus diagonal and three-point terms.
HL: Q(h,d) ~ S4(h,d)(w - |d|), with mean over even d of S4 equal to 2 S(h)^2 (THEORY_x5), hence
sum_d S4 (w - |d|) ~ S^2 w^2 and sum_d S4 ~ 2 S^2 w.

## 1. Variance bookkeeping (exact algebra)

E[sum E^2] = sum_h Var R(h) + sum_h (E[E(h)])^2. Write the true means as
R(h) = S w (1 + eps_2(h)) + (offsets) and Q = S4 (w - |d|)(1 + eps_4) + (offsets). Then

    E[sum E^2] - Z = sum_h (eps_4 - 2 eps_2) S^2 w^2 + (absolute per-tuple offsets: c4 - b2 form)

where Z = D + 3pt + HL4 - sum S^2 w^2 is the HL model. Two cases:

* A uniform density factor (1 + a) per point gives eps_2 = 2a, eps_4 = 4a: no excess. More generally any
  smooth 1-point modulation m(t) of the density gives sum_d (4-point offsets) = w x (pair offset) exactly, so
  the excess vanishes. This covers the -log 2 pi boundary of psi, the -log t drift of psi_odd (dropped powers
  of 2) and the linear zero terms. (THEORY_x5 found the boundary cancellation; this is the general form.)
* A pair-level relative excess eps on every pair, additive over the pairs of a tuple (eps_4 = 6 eps) gives
  excess 4 eps sum S^2 w^2.

## 2. The pair excess is fixed by the sum rule and the Montgomery-Soundararajan constant

Exact: sum_h R(h) = (psi_odd^2 - sum_odd Lambda^2)/2. MS (theorem, with the tent weight):
sum_h S(h)(x-h) = x^2/2 - (1/2) x log x + (1/2)(1 - gamma - log 2 pi) x + O(x^{1/2+eps}).
The measure (S(h) - 1) dh is -dh/(2h) on [1, x] plus a point mass A0 = -(gamma + log 2 pi)/2 at small h
(and oscillation). Since int_1^x (x-h)/h dh = x log x - x + 1 = int_1^x log t dt, the -1/(2h) part cancels the
diagonal sum Lambda^2 = x log x - x exactly. With psi_odd = x + Delta_odd (all 1-point offsets inside Delta_odd),

    sum_h E(h) = x Delta_odd + Delta_odd^2/2 - A0 x,

so after the modulation part the true pair counts exceed HL by b x, b = -A0 = (gamma + log 2 pi)/2 = 1.207546.
Data check (20 known x): sumE/x - Delta_odd = 1.208 .. 1.319 (the excess over b is Delta^2/(2x)).

Reading: the singular series loses mass b at small separations; the truth (whose total is pinned by the
sum rule) has it back. In a finite population the return is uniform: eps = b x / sum S w = 2b/x per pair, for
every separation. F_2[t] is the exact analogue: sum_g S(g) = q^n - n - 2, the "n" matches the diagonal, the
"2" is A0, and the measured pair excess is r2 = 2 (W4b).

## 3. Pairwise additivity from marginal consistency

Summing the k-point function over the free position of its k-th point must reproduce the (k-1)-point function
times psi, minus the coincidences (which carry the Lambda^2 weights). In HL the new point has (k-1) cross pairs;
each contributes its -1/(2 dist) deficit (matching the coincidence logs, as in section 2) and its point mass A0
on both sides (weight = number of positions). Matching the constants with uniform relative excesses gives

    eps_k x (x...) : eps_k - eps_{k-1} = (k-1) eps,   eps = -2 A0 / x,

the same eps at every level, hence eps_k = C(k,2) eps (checked at k = 2, 3, 4 in the continuum with the tent
geometry). W4b found exactly this over F_2[t]: four-point excess 12/q^n = 6 x 2/q^n (lambda = 1.0015 +- 0.006).

## 4. Result

    c_bulk = 4 eps sumS2W2 / W1 = 2 eps sumS2W2/sumS2W = (8/3) b = (4/3)(gamma + log 2 pi) = 3.22012

(sumS2W2/(x sumS2W) = 0.666667 for x >= 2^20, the tent average of w^2 over w). Constant in x; corrections are
O(log x / x).

Zeros of zeta. The modulation part of E(h) is S(h) Zh, Zh = Delta(x) + Delta(x-h) - Delta(h). Its square is not
in the HL series. With random phases, E[Zh^2] = x sum_rho |1 + (1-theta)^rho - theta^rho|^2/|rho|^2, theta = h/x,
and the theta-average gives 2 sum_rho 1/|rho|^2 (the cross terms cancel: int (1-t)^rho = int t^rho, and the
last one is exponentially small in gamma). So c_zeta = 2(2 + gamma - log 4 pi) = 0.09238 on average; the realized
value moves with Delta(x)^2/x (known data: slope 1.2 +- 1.3 of the residual on Delta^2/x, consistent with 1).

    c_th = 3.2201 + 0.0924 = 3.3125.

## 5. What is rigorous and what is not

* Rigorous: the sum rule; the MS tent constant (theorem; reproduced by hl7 to 1e-13); the variance algebra of
  section 1 given the stated forms; the vanishing of the excess for any smooth 1-point modulation.
* Heuristic: that the missing mass returns as a uniform relative excess (finite-population picture), and
  pairwise additivity beyond what marginal consistency forces (the uniform-relative form is assumed, then the
  coefficients are forced); random-phase zeros; independence of the zero term from the rest.
* Not modelled: prime powers (b/sqrt x, b about 6.5 in kappa, X1), the T4 sampling error, the zero noise.

## 6. Known-data checks

* Profile: the h-profile of the residual at 2^12 .. 2^18 (X1 exact per-bin HL, old engine) follows S^2 w^2
  (the relative form) with coefficient 9.65 .. 10.05 at 2^15 .. 2^18 vs derived 8b = 9.66; the per-tuple W1 form
  fits 2 to 3 times worse. (X1's earlier statement that the excess is "one unit per tuple" was based on the
  S-class split, which tests S^2 against S, not w^2 against w; profile.py.)
* Totals: c_th is high against the large-x totals (weighted c over the 7 largest known x 2.748 +- 0.135, 4.2
  sigma below 3.3125); chi2 on 20 known x 43.7 (M_th) vs 15.8 (c = 3). So the mechanism has the right shape and
  the right size at small x but over-predicts by about 15 percent at x >= 1e7. Open: a negative relative-O(1)
  piece that grows in importance with x, or a bias in T4 at large x (a 0.6 percent bias in T4 would do it).

## 7. After the blind round (added 2026-12-17 23:45 UTC; RULES_x16.md and PRED16.json unchanged, hashes OK)

Blind data (x = 3e8, 3.8e8, 4.8e8; written 22:55:44, 23:13:48, 23:43:16): c_meas = 2.415, 2.597, 2.577
(+- 0.35 each), weighted 2.526 +- 0.206. M_th (3.3125) chi2 14.79 > 11.34: REJECTED; M_emp and M_const both beat
it by dchi2 >= 4. Primary verdict: FAIL. M_bulk (3.2201) also rejected (11.55). M_ab (X5 frozen a + b/log x)
chi2 0.31, best. Joint 23 x: M_th 58.5, M_bulk 43.3, M_const 21.3, M_emp 20.8, M_ab 7.7.

Reading: the derived mechanism gets the shape (S^2 w^2 profile at small x, S^2 class weighting) and the size at
x <= 2^20 (c_meas/c_bulk about 1.0), but the measured excess falls below it as x grows (ratio about 0.9 at
2^22 .. 2^25 and about 0.78 at 3e8 .. 5.4e8). So either the return of the missing mass is not uniform over all
separations at finite x (only part of the -A0 x is returned as a pairwise excess, the rest in some 1-point-like
way that cancels in kappa, with the returned fraction falling slowly, like 1 - k/log x), or the four-point
pairwise additivity holds only asymptotically. Neither was derived. The c = 3 value has no derivation either;
the data now lean to a slow decline (M_ab) over a constant.
