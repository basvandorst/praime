# z_straddle: straddling-pair split of the column variance (fork, registered)

Cell: p = 1 mod 4 in [300000, 400000), 3920 primes; odd squarefree k; 16-group prime bootstrap (120 resamples).
Exact identity per k: (S_k^2 - P_k)/P_k = Same + Strad, Same = (S_<^2 + S_>^2 - P)/P, Strad = 2 S_< S_> / P,
S_< over primes with b p <= k, S_> over b p > k; Strad' = (-1/k) Strad.

## Peak band, split at p = k (b = 1), bin r in [0.9, 1.1]

| class | Same | Strad' | V |
|---|---|---|---|
| k = 1 mod 4 | 0.197 +- 0.021 | 0.159 +- 0.025 | 0.356 +- 0.034 |
| k = 3 mod 4 | 0.129 +- 0.021 | 0.233 +- 0.017 | -0.104 +- 0.026 |

Side bins [0.8,0.9) and [1.1,1.25): all four terms within 0.06 of 0.

- (A) Same_1 = Same_3: differ by 0.068, 2.3 s.e. (marginal fail).
- (B) Strad'_1 = Strad'_3: differ by 0.074, 2.5 s.e. (marginal fail).
- (C) Strad'/Same = 0.81 (class 1, pass) and 1.81 (class 3, outside [0.7,1.3], inside the refutation range [0.3,3], same sign).
- (D) V_1 - V_3 = 0.460 +- 0.043 vs 2 Strad' (pooled) = 0.392 +- 0.030: 1.3 s.e., pass.

Reading: at k ~ p the straddling pairs (p < k < p') carry a positive correlation of the same size as the same-side pairs; the
sign (-1/k) turns it into +0.2 for k = 1 mod 4 and -0.2 for k = 3 mod 4. The class contrast at the peak is the straddling term (D). The
small residual class dependence in Same and Strad' (2.3-2.5 s.e.) is not resolved.

## Far band, split at p = k/5 (b = 5), r in [4, 5.5]

| class | Same | Strad' | V |
|---|---|---|---|
| k = 1 mod 4 | 0.054 +- 0.011 | 0.076 +- 0.008 | 0.130 +- 0.014 |
| k = 3 mod 4 | -0.026 +- 0.012 | 0.028 +- 0.009 | -0.054 +- 0.018 |

- (E-A) Same_1 - Same_3 = 0.080, 4.8 s.e.: fail. (E-B) 0.048, 4.0 s.e.: fail. (E-C) ratio -1.07 for class 3: sign mismatch, refutation clause.
- (E-D) V_1 - V_3 = 0.184 vs 2 Strad' = 0.104 +- 0.012: 3.0 s.e., fail.

Reading: the 4-5.5p excess is NOT a single straddle at the shift 5p - k. The class dependence sits inside the same-side term too, so the
far excess is a genuinely 2-adic (k vs 4k, 9ww) effect of the whole column, not a pair-geometry effect at one shift.

Files: PREDICTION.txt (registered 19:58 UTC before the run), straddle.py, peak.log, far.log, stats_peak.json, stats_far.json.
Status: peak mechanism supported (D pass, C half pass, A/B marginal); far mechanism refuted.
