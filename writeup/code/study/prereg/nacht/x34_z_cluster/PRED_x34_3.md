# PRED_x34_3 (registered before any per-class data exist), agent X34, 2026-12-18

Question: with which arithmetic weight does the residual r enter E(h)^2? W1 normalises by S(h)^2. Two readings:
  H_S2: delta E(h)^2 = -2 a(x) S(h)^2 (x-h)^2/x   (two independent pairs, each with density S(h)); r in c units is
        then the same in every arithmetic class of h.
  H_S1: delta E(h)^2 = -kappa0 (ln x - c0) S(h) (x-h)^2/x  (one power of S, like the coincidence deficit of the
        HL four-point function, whose long-range tail is -S(h)(ln d + A)/(2d)). Then r in c units is proportional
        to <S>/<S^2> in the class: 1.5 r_tot for 3 not| h, 0.75 r_tot for 3 | h (1.625, 1.219, 0.813, 0.610 for the
        four classes none, 5|h, 3|h, 15|h). The measured slope lambda = 0.107 would mean kappa0 = 4 prod lambda = 0.49.
I have no derivation of either; H_S1 is suggested only by the logarithm and by kappa0 coming out near 1/2.

Method: classes c = 2 [3|h] + [5|h]. Per class: c_raw = (sum E^2 - D_c - T3_c - T4_c)/W1_c with D_c the true diagonal
sum_n f(n)^2 f(n+h)^2 over the class (FFT, tr2.c), T3_c and T4_c exact (hl29c.c = hl29.c with class accumulators,
exact mode), r_c = c_raw - (true sum L_210^2 + 2 true cross)/W1_c - HLC_c, HLC = 2.64695, 3.09299, 3.21383, 3.28020
(exact brute force of HL[sum L_210^2] by class at x = 8192, hl3c.c; 4096 gives the same to 0.006).
Note: this uses absolute units (no rescaling of the data by diag_th/D as in x29's perbin). On the pipeline check
(x = 92682, total only) the two conventions differ by 0.066 in c: 3.233 here, 3.167 with perbin. That difference
is an O(x^-1/2 log^2 x) convention term; it matters for cycle 2 and is discussed in the results.

Fresh data: x = 40000, 56000, 80000, 112000, 160000, 224000, 320000, 448000 (q3.sh; none of them run before).
Statistic: Delta = r(3 not| h) - r(3 | h), W1-weighted within each group, mean over the eight x.
P3 (primary, H_S1): Delta <= -0.125. (H_S2 gives 0; pure H_S1 gives 0.75 r_tot, about -0.2; if only the
logarithmic part carries weight S it is more negative still.) PASS if Delta <= -0.125, FAIL otherwise.
The four class means are reported whatever the verdict. No reruns.
