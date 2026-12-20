# X29 registration 4 (dated 2026-12-18): the "three short-pair lines" structure of c(theta)

Time = mtime of REG_x29_4.sha256. Earlier registrations are unchanged.

## Origin (honest)

Found post hoc on the development set (9 x, 2^20..2^24) and seen on ONE fresh x (220000000): with
g(theta) = (1 - 2 theta)_+ / (1 - theta), the band profile is c_corr(theta) = alpha + beta g(theta) with
alpha = 2.074 +- 0.036, beta = 1.887 +- 0.060 (chi2 36.2 for 54 dof) on the 9 development x, and alpha 1.99 +- 0.20,
beta 1.39 +- 0.36 at 2.2e8 (posthoc_ab.py).

Reading (derived, heuristic): for fixed h the excess over HL is O(x), so it lives on codimension-one sets of the
(n, m) square of four-point tuples (n, n+h, m, m+h), i.e. on lines where a CROSS pair is short:
* d = m - n near 0: two short pairs, (n, m) and (n+h, m+h); line length x - h (every theta);
* d near +h or -h: one short pair, (n+h, m) or (n, m+h); line length (x - 2h)_+ (only theta < 1/2, the T3 zone).
One unit of excess per short pair per unit line length gives exactly c(theta) = [2(x-h) + 2(x-2h)_+]/(x-h) =
2 + 2 g(theta), whose W1 average is 2 + 2 (1/4)/(1/2) = 3: the "3 positions per tuple". The development data match
alpha = 2, beta = 2. The 3 - 2.66 deficit would then sit in beta (the d = +-h lines, near-three-term-progression
configurations), with the d = 0 line exact at 2.

## Test set (no data exists at these x at registration)

130000000, 170000000, 460000000, 240000000, 150000000, 190000000 (whichever complete). Excluded: 220000000 (seen),
280000000 (its data may finish while this is written).

## Rules (verdict29_4.py, frozen). Per x, WLS fit of c_corr on the 8 equal bands, sigma per band =
sqrt((1.25 se_T4)^2 + (5e-4/sqrt 2)^2)/w_b; alpha and beta pooled by inverse variance over the test set.

* R4a: alpha = 2 exactly: PASS if |alpha - 2|/sigma < 2.58.
* R4b: beta declines from small x: PASS if (1.887 - beta)/sqrt(sigma^2 + 0.060^2) > 2.58.
* R4c: alpha does not change from small x: PASS if |alpha - 2.074|/sqrt(sigma^2 + 0.036^2) < 2.58.
* R4d: the two-parameter form fits: summed chi2 < 99 percent point for 6 n dof.
Expected if the structure holds with c about 2.65: alpha about 2.0 +- 0.08, beta about 1.3 +- 0.15 for 6 x (R4a, R4b,
R4c, R4d all PASS). If instead the decline is spread evenly, alpha drops to about 1.65 (R4a and R4c FAIL).

Hashes in REG_x29_4.sha256 (this file, verdict29_4.py).
