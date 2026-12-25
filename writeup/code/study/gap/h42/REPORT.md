# gapH42 report: I = 2.71252 +- 0.00001, C_v = 0.54967, 4I/pi = 3.4537 = Balog–Deshouillers' 3.453...

Exact reduction (proved): with d_m = ||theta_0 + m s||, line m is non-empty iff d_m < W_m/2 and has >= 2 points iff
1 - d_m < W_m/2; so for W_m < 1 the non-empty set is an arc A_m (length W_m, centre -m s), for 1 <= W_m < 2 the
two-point set is an arc B_m (length W_m - 1, centre -m s + 1/2), for W_m >= 2 everything. With m1 the first line of
width >= 1: P(edge | lambda, phi, s) = |B_{m1} \ union_{m<m1} A_m|, a finite union-of-arcs measure (brute-force check
4.6e-5 = grid). Closed forms: P_edge = 1 - lambda/4 on [0, 2] (confirmed; I-part (3/2)2^(2/3) - (3/20)2^(5/3) = 1.904881);
tail P_edge ~ 8/(3 lambda^2) (derived: all mass at ||s|| < 2/lambda where the arcs nest; measured P lambda^2 = 2.667 at
128, 256, 512; exponent -1.9992); tail of I beyond Lambda = 2 Lambda^(-4/3) = 0.000488 at 512.

Numbers: quadrature (exact theta_0 measure, s grid, Gauss in phi and log lambda) I(<= 512) = 2.7120287 (Ns 4096) and
2.7120318 (Ns 16384): I = 2.71252 +- 0.00001. C_v = 2I/pi^2 = 0.54967, c' = 0.6925, 4I/pi = 3.4537.
Independent MC (new code, 8e7 samples): I(<= 512) = 2.70955 +- 0.00178 (1.4 se); two-point-edge fraction 0.5836.
Closed form: none found (identify gives spurious surds).

Verdict: our disc constant is 3.4537, matching Bárány's quote of Balog–Deshouillers "3.453..." in every digit quoted;
the earlier 3.449 was h30's MC truncation/noise (I = 2.709). Section 63's exact average 3.4503 +- 0.005 is consistent.

Files: DERIVATION.md, pedge_exact.py, tail.py, mc_check.py, run_a.log, run_b.log, tail.log, mc.log, json outputs.
