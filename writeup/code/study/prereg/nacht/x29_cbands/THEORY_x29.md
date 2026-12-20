# X29 theory: what each mechanism predicts for c per shift band (written before any band-resolved data)

Written 2026-12-18 about 09:22 UTC (time = mtime of THEORY_x29.sha256). At this time the calibration queue
(cal_queue.sh, x <= 2^24 only) was producing files in cal/, but none of them had been opened or analysed. No data
of any kind exists at the fresh x. Corrections only via new dated files.

## 1. Band decomposition (exact bookkeeping)

Every term of the model is a sum over even h, so it splits over h-bands exactly:

    sum_{h in b} E(h)^2 = diag_b + 3pt_b + 4pt_b + extra_b,

* diag_b = sum_{h in b} sum_n f(n)^2 f(n+h)^2. Its band share is smooth: d_b = int_b J / int_0^1 J with
  J(h) = int_0^{x-h} log t log(t+h) dt (HL with S averaged over the band; error O(log x / x)). d_b is checked
  against an exact pair sum at small x (diagcheck.c). Sum over bands = D exactly.
* T3_b, W1_b, sumS2W2_b: exact population sums of hl17, accumulated per stratum (hl29.c; the 32 strata of hl17 are the
  32 h-bins of energy5 up to one row at each edge, relative 3e-7).
* T4_b: hl17's cross-fitted GREG split per stratum: avg-fold coefficients times the stratum population totals plus the
  stratum's cross-fitted residual mean (sums to hl17's d4cf_est to 1e-13, checked at 2^24). se_b from the stratum
  residual variance (sums in quadrature to hl17's d4cf_se). C4p correction applied per band as in X17/X23.
* E2_b = energy5's binE2 (32 bins of h/x), unchanged engine.
* V_b = sum_{h in b} E_lin(h)^2 / D from lin29.c (lin.c plus a per-bin output of the same cell sums; G = 1024 cells, 32
  per bin, totals byte-identical to lin.c).

Per band (kappa units; hl quantities over D_th as in X23, data over the exact D):

    c_raw(b)  = (E2_b/D - d_b - T3_b - T4_b) / (W1_b/D)
    c_nl(b)   = c_raw(b) - V_b / (W1_b/D)                       (all realised Q0=2310 linear energy removed; K-free)
    c_lin(b)  = K s_b x^2/D / (W1_b/D) = 0.4346 K s_b / omega_b    (mean linear energy, s_b = band share of K)
    c_corr(b) = c_nl(b) + c_lin(b)                               (= X15/X23 correction restricted to the band)

omega_b = W1_b/W1. The W1-weighted mean of c_corr(b) over bands is exactly the global c_corr.

Bands (in units of x/32): B1 = [0,4), B2 = [4,9), B3 = [9,16), B4 = [16,32), i.e. h/x in [0,.125), [.125,.281),
[.281,.5), [.5,1). They are chosen so that omega_b is nearly equal: 0.234, 0.249, 0.267, 0.250. Eight equal bands of
4 bins are reported descriptively.

## 2. Mechanisms and their band profiles (shape vectors, W1-weighted mean 1; shapes.py, shapes.json)

Write the excess per h as X(theta), theta = h/x; c(b) = int_b X / int_b w with W1 density w ~ (1 - theta).

| mechanism | X(theta) | shape over B1..B4 | eight bands |
|---|---|---|---|
| M1 F2-style finite population: a fixed number (3 over F2[t]) of extra coincidence positions per four-point tuple; over Z the number of positions per h is x-h | ~ (1-theta) | 1, 1, 1, 1 (flat) | flat |
| M2 uniform relative return on all pairs (X16) | ~ (1-theta)^2 | 1.408, 1.199, 0.924, 0.500 | 1.41 ... 0.13 |
| M3 window / parallelogram geometry (X18, exact window identity, pairwise additive) | I(theta) | 1.368, 1.184, 0.911, 0.566 | 1.37 ... 0.40 |
| M4 scale-free edge layer at n near x-h (deficit ~ number of boundary tuples / interior tuples) | ~ 1 | 0.533, 0.628, 0.821, 2.000 | 0.53 ... 8.0 |
| M5 small-h effect (singular-series structure at h << x) | concentrated at theta -> 0 | all of it in B1 (1/omega_1 = 4.27, 0, 0, 0) | bin 0 |
| M6 prime powers | O(x^(-1/2)) | no measurable profile at 1e8 (< 0.01 in c) | - |
| M7 Lambda-density weight instead of (x-h): X ~ J(h)/log^2 x | | 1.008, 1.011, 1.006, 0.976 (x = 2.2e8) | 1.01 ... 0.90 |
| M8 mean linear (major-arc) energy geometry, I(rho) per zero (X28) | | c_lin(b) = 0.4346 K s_b/omega_b | |

M8 in more detail (derived here). For a zero rho = 1/2 + i g of L(s, chi), chi(-1) = s, the diagonal profile in
u = h/x is |(1-u)^rho + s(1 - u^rho)|^2.
* Large g (I = 2 shortcut): profile 2, flat in u, so c_lin(theta) ~ 1/(1-theta): shape M4 (0.533, 0.628, 0.821, 2.0).
* Family limit (large conductor, zero density (log q)/2pi uniform down to g = 0, even and odd averaged): the cross term
  cancels and (1/2pi) int (2 - 2 u^(1/2) cos(g log u))/(1/4+g^2) dg = 2 - 2u = 2(1-u): exactly the W1 weight, so
  c_lin is FLAT, and the mass halves (K/K_{I=2} -> 1/2; X28 has 0.75 at Q0 = 2310).
  Reading: Delta(x) - Delta(h) behaves like a short-interval sum with variance ~ (x-h), the F2-like (Poisson) form.
* Low zeros (g -> 0), even/odd averaged: 2 - 2 u^(1/2), below the Poisson profile by 2 u^(1/2)(1 - u^(1/2)).
So s_b lies between the M4 shape (sparse zeros) and the flat shape (dense low zeros). It will be calibrated from lin29
at x <= 2^24 (K-shares are scale free in the random-phase model) before registration.

Consequences that the band data can separate:
* M1 (F2-flat for the whole excess): c_corr(b) flat. Then c_nl(b) = c - c_lin(b) is NOT flat if s_b/omega_b varies.
* M1 applied only to the non-linear part, with M8 supplying the linear part: c_nl(b) flat, c_corr(b) = flat + c_lin(b).
* M2/M3: c_corr(b) falling with theta, B1/B4 about 2.4-2.8.
* Deficit localisation (c = 3 baseline): c_corr(b) = 3 + delta * shape(b). With delta about -0.35 (X23/X28):
  flat deficit 2.65 everywhere; M4 deficit 2.81, 2.78, 2.71, 2.30; M5 deficit 1.51, 3, 3, 3; M2/M3-type amplitude loss
  2.51, 2.58, 2.68, 2.82 (M2).

## 3. The drop from small x (K-free)

c_corr(b, x) - c_corr(b, x') = c_nl(b, x) - c_nl(b, x') when s_b is scale free (c_lin(b) does not depend on x). So
where the decline of c with x happens is measurable without K: compare fresh-x c_nl(b) with the small-x reference
(calibration x in 2^20..2^24). Shapes of the drop: same table (flat = spread evenly; M4 = at large h; M5 = small h;
proportional to the reference profile = uniform amplitude loss).

## 4. What is rigorous and what is heuristic

Rigorous: the band bookkeeping (each term is an exact sum over h); the W1-weighted mean identity; the family-limit
integral 2(1-u) (an exact Fourier integral, given the uniform zero density); the I = 2 large-g limit. Heuristic: the
mechanism profiles M1-M5, M7 (each is a model of where an excess sits), the use of the family limit for finite
conductors, scale-freeness of s_b (random-phase diagonal; finite-x beats of low zeros make the realised V_b
fluctuate, which the realised-V subtraction removes).
