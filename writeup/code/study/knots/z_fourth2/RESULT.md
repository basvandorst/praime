# Re-registered Z test of the fourth-cumulant excess (KNOTS 9gg, loop 115 follow-up)

Registration: PREDICTION.txt (Thu Dec 24 16:01:36 UTC 2026, before any run). Scripts: zf3.py (two-prime point, single pass), zf4.py + combine.py (segmented, four-prime point and control), runA.sh; logs runC.log, runA.log, runA700.log (first run, bootstrap baseline wrong, original-sample values identical).

Setting: S_k = sum_{p in [x,2x], p = 1 mod 4} (p/k), k odd squarefree <= 4M, weight Phi_4(k/M). kappa4_c = m4 - 3 m2^2 (central). Baseline for N independent signs: kappa4 = -2N. Excess X = (kappa4_c + 2N)/N.
Errors: prime bootstrap (resample the N primes with replacement; 100 resamples for the segmented runs, 200 for the two-prime point). For a resample with multiplicities w_p the baselines are sum w_p^2 (second moment) and -2 sum w_p^4 (fourth cumulant); without this correction the bootstrap s.e. is 30 times too large (runA700.log).
Decomposition: X is compared with the genuine four-distinct-primes term (ordered quadruples of distinct primes, weighted family mean, divided by N), computed exactly from the power sums.

| clause | x | M | N | m2/N | X | boot. s.e. | four-distinct/N |
|---|---|---|---|---|---|---|---|
| (A) 4x^2 | 700 | 1.96e6 | 50 | 0.9988 | +0.363 | 0.52 | +0.355 |
| (A) | 1400 | 7.84e6 | 91 | 0.9991 | +0.344 | 0.52 | +0.338 |
| (A) | 2800 | 3.14e7 | 161 | 0.9996 | +0.971 | 0.42 | +0.969 |
| (B) 10x^2 | 700 | 4.9e6 | 50 | 0.9981 | -0.125 | 0.36 | -0.137 |
| (B) | 1400 | 1.96e7 | 91 | 0.9986 | +0.057 | 0.35 | +0.047 |
| (C) 2x | 2000 | 4e3 | 122 | 1.009 | -25.4 | 30.7 | -25.5 |
| (C) | 4000 | 8e3 | 230 | 1.012 | -20.3 | 54.4 | -20.2 |
| (C) | 8000 | 1.6e4 | 421 | 1.008 | -25.3 | 60.7 | -24.8 |

## Verdict against the registration
- (A) four-prime point M = 4x^2: X positive at all three x (+0.36, +0.34, +0.97), all in [0.1, 1.0]; pooled (inverse-variance) X = 0.621 +- 0.276, 2.26 s.e. above 0. PASS (the 2 s.e. clause just met; single values are 0.7-2.3 s.e.).
- (B) control M = 10x^2: X = -0.12 +- 0.36 and +0.06 +- 0.35: within 2 s.e. of 0 (|X| < 0.1 fails at x = 700 but the alternative clause holds). PASS.
- (C) two-prime point M = 2x: X negative at all three x (-25, -20, -25 in units of N), but each within 1 bootstrap s.e. (31, 54, 61). PASS on the registered sign clause, not significant: the prime bootstrap says the two-prime-point fourth cumulant of a dyadic shell is not measurable at these N (loop 115's k-block jackknife underestimated the error by a factor ~10). The second-moment excess is small (m2/N - 1 = 0.008-0.012), as the proviso said.
- (D) m2/N - 1 at M = 4x^2: -0.0012, -0.0009, -0.0004. PASS.

## Reading
X equals the genuine four-distinct-primes term to 0.01-0.02 at every point (last column): the pair-type cross terms (S^2 P2 etc.) cancel against the Wick and sign baselines, so the excess at the four-prime self-dual point IS the mean over ordered quadruples of distinct primes p1..p4 of sum_k Phi_4(k/M)(p1 p2 p3 p4/k)/sum_k Phi_4, times N^3. In F_q[t] terms this is Q_4(n, 2n)/(#g I^3): the four-prime self-dual term, positive (Theorem 2'(4) gives sum_d Q_4 = 4 Q_4(n,0) > 0 with the lower d negative). Size in Z: 0.3-1.0 N, growing with x (0.36, 0.34, 0.97 at N = 50, 91, 161; too noisy to fix the growth law; a 1/ln-type or N-linear law both fit). Lesson for the ladder: a four-prime analogue of the Mobius ladder of 9ff should reproduce X; not attempted here.

