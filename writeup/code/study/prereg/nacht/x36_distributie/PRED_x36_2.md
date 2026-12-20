# PRED_x36_2 (agent X36). Window test over Z. Written before any number from a shifted window (k >= 1) exists.

## Object
f = Lambda (prime powers included) on the odd n in (y_k, y_k + x], sites k' = 0 .. x/2 - 1, lags h = 2j < x.
R(h) = sum f(n) f(n+h) inside the window, E = R - S(h)(x-h), f#(n) = 4.8125 1[(n, 2310) = 1], phi = f - f#,
L(h) = sum_n phi(n)[f#(n+h) + f#(n-h)] (X34's L_W at W = 2310), Q = E - L. All by FFT (win36.c), exact.
DEVIATION 1 (stated in advance): the windows are aligned to the sieve level, y_k = 2310 round(k x / 2310) (shift below
1155, 0.4 percent of x at 2^18), so that f# is the same pattern in every window and the off-diagonal part of
HL[sum L^2] is the same number in every window (gate 3 below: identical to 13 digits).

## Statistic: the full X34 decomposition, taken as a difference to the origin window
Reference of the bilinear energy in window k:  HLQ_k = D_k + T3_k + T4 - HLL_k, with
* D_k: the diagonal (n = m terms), sum_h sum_n f(n)^2 f(n+h)^2 of the window, measured exactly;
* T3_k = hl29's n3 with the offset in the logarithmic weight: 2 sum_{3|h} S3(h) [lgamma(y+x-h+1) - lgamma(y+h+1)];
* T4: hl29's exact four-point sum (stored exact-mode values of X29/X34: hlex262144, hlex131072, hl65536), a pure
  singular-series sum, independent of y;
* HLL_k = HL[sum L^2] = OD + Hd_k, Hd_k = sum_h sum_n F_h(n)^2 (f#(n) ln n - f#(n)^2) exact for every window,
  OD (off-diagonal, window independent) fixed by X34's closed form at the origin: HLL_0 = -2.844797 W1.
* HL cross term 2 HL[sum L Q]: taken as zero (X34: 0.013 W1 at x = 8192, falling like 1/x); NOT re-derived for shifted
  windows (argument only: it is of order x log^2).
Two normalisations, both computed for every window:
  eps_A(k) = 100 (HLQ_k - sum Q_k^2)/D_k                          (absolute, realised diagonal)
  eps_R(k) = 100 [1 + (T3_k + T4 - HLL_k)/Dt_k - sum Q_k^2 / D_k]   (X29/X34 ratio convention, Dt_k = X29's diag_th with
             the integrals taken over (y_k, y_k + x])
Positive = energy deficit. eps(k) - eps(0) contains no closed form and no T4: only FFT numbers, lgamma and Hd.
Class split (no reference needed): d_c(k) = 100 [dD + dT3 - dHd - d sum Q^2]_c / D_k,c for c = (3 | h), (3 not| h),
d = window k minus origin window; the same for the bands B1..B4 of theta = h/x.

## Gates passed (numbers in CYCLES_x36.md), all at the origin or on controls
1. y = 0, x = 2^18: sum E^2, its 3|h part, the diagonal, n3, sum S^2 w equal X29's e262144/hlex262144 to all printed
   digits; sum L^2 and sum L E at W = 2310 equal X34's tr.c values (c2/t262144.txt) to 11 digits.
2. X35's random sieve (z = 1061, seeds 1..3) through win36: sum E^2, diagonal, sum L_2^2, sum L_2 E, sum L_2310^2,
   sum Q_2310^2 equal null35c's to 4e-13. So X35's null result for this code path carries over (eps_null = -0.022 +-
   0.059 at 2^18, pooled -0.008 +- 0.035 percent of D). I did NOT rerun 1000 realisations, and there is NO random
   control of the shifted-window pieces with logarithmic weights (T3 offset, Hd).
3. HL[sum L^2] at x = 4096, W = 2310: brute force (bf36.c, hl3's formula with offset) at y = 0 equals hl3 (-1.11990660e8);
   at y = 4620, 131670, 263340 the off-diagonal part is identical (-3.450050159629e8) and the diagonal part equals
   win36's Hd per cell to 13 digits.
Found at the gates, about the origin value itself (x = 2^18): X34's published 1.376 percent uses X29's l-file for the
linear part (sum L^2 = 1.404e11); with the exact sum L^2 (1.3416e11, X34's own tr.c number) and the cross term the same
convention gives eps_R(0) = 1.201, and with the realised diagonal eps_A(0) = 0.958 (D/Dt - 1 = -0.31 percent, half of
it prime powers). The origin value is therefore known to +-0.2 only, and it depends on the convention.

## Data (q2.sh, one run, no reruns, no selection)
x = 2^18: k = 0 .. 128 (k = 0 is the gate side). Groups near k = 1..3, middle 4..15, far 64..128.
x = 2^17: k = 0 .. 3 (second near set, as the brief allows). x = 2^16: k = 0 .. 3 (supplementary near set, reported only).
Error = window-to-window scatter / sqrt(n). The near windows at 2^17 (k = 2, 3) are the two halves of the 2^18 window
k = 1, so the pooled near se is multiplied by 1.25.
Noise estimate: unknown for the primes; X35's random sieves scatter by 1.6 to 2.0 percent of D per realisation.
If the primes do the same: se(near, 6 windows) about 0.9, se(far, 65 windows) about 0.22.

## Decision rule (verdict2.py, frozen)
PRIMARY, the brief's rule with its literal thresholds, on eps_R (X34's convention, origin value 1.20):
  ORIGIN if eps_near <= 0.35 and eps_near + 2.58 se_near <= 1.4;
  PINNED TOTAL if eps_near >= 0.9 and eps_far <= eps_near - 2.58 sqrt(se_near^2 + se_far^2);
  otherwise UNDECIDED.   near = k 1..3 at x = 2^18 and 2^17 pooled (6 windows); far = k 64..128 at 2^18.
  (also printed: the same rule with near = 2^18 only.)
COMPANION (my addition, reported next to the verdict, does not replace it): the same rule on rho = eps_A(k)/eps_A(0)
  with thresholds 0.25, 0.65 and 1.
FAR statement (reported): eps_far against 0 and against the origin value, in standard errors.
Class split and bands: reported as differences to the origin window.

## Expectation (as registered in PRED_x36_1): the residual stays; eps_near and eps_far in [0.7, 2.1], equal within
errors; verdict UNDECIDED or PINNED TOTAL. I add, having thought about it since: if Hardy-Littlewood holds with
square-root errors uniformly, eps must go to 0 as y/x grows, so a fall between near and far would not surprise me;
the form P' says far = 0.74 of the origin value. Risk: near group noise-limited.
