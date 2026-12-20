# X27 referee report on X23 ("c = 3 REJECTED")

Scripts (own code, no import of X15/X23 verdict code): ref27.py, ref27b.py, ref27c.py in this directory.
Inputs read only: x23_crace/{REG,PRED,hl,data}, x15_denoise/{RULES,AMEND,lin.c,mkpred15.py,lin_train}, training
e-files of X1/X5/X14, x17_exactT4/RESULTS_x17.md.

## Verdict

**Stands with caveats.** The comparative result (M_ab2 beats M_const, dchi2 far above 4) is robust to every
perturbation I tried. The absolute statement "c = 3 rejected at 99 percent" is **conditional on the frozen mean
term K**. It holds at the registered K and under its naive uncertainty, but it is marginal (chi2 about 16-18 against a
limit of 16.81) once the systematics that are common to all six x are put into the covariance as correlated terms. The
fair summary is: c = 2.66 +- 0.08 (K uncertainty included), with 3 lying about 4 sigma away, and 3.1 sigma in a
pessimistic case. That is strong evidence against 3, but "5.1 sigma" overstates it.

## 1. Registration order and hashes: OK

* `sha256sum -c` passes for REG_x23.sha256 (REG_x23.md, mkpred23.py, verdict23.py, queue_*.sh, tab15.py, hl17.c,
  energy5.c, lin.c), for all six PRED_*.sha256 and for all six hl/hl17_*.sha256.
* lin.c, energy5.c and tab15.py are byte-identical to X15's frozen copies (same sha256 as in RULES_x15.md).
* mtimes: REG 02:26:18. For each x: hl17 done, then PRED (2-4 s later), then data e/l (3-21 min later). The pipeline log
  and queue_data.sh enforce PRED before energy5/lin.
* No prime data existed at the six x before: a search of the programme tree finds only X18's theory hl7 files at 1.4e8
  and 1.8e8.
* verdict23.py differs from verdict15b.py only in the x list, the limit table, one label and the output file name.

## 2. The dev correction

**What lin.c computes is what X15 claims.** With f = M + delta (M = Q0/phi(Q0) on n coprime to 2310), the two cross sums
reduce exactly to residue-class errors Delta_a. lin.c evaluates
E_lin(h) = dens * sum_a [1{(a+h,Q0)=1} Delta_a(x-h) + 1{(a-h,Q0)=1}(Delta_a(x) - Delta_a(h))].
I checked the indexing: mid[G-1-k] = x - mid[k], and w = tab[G] - tab[k]. The residue average runs over the even h mod
2310, and len/2 even h are counted per cell. The approximations:
* Delta_a is piecewise constant on G = 1024 cells. The relative cell size is fixed, so the effect is scale-invariant to
  first order. X15 measured < 0.1 percent at 2^22.
* Prime powers of 3, 5, 7, 11 are dropped ("other", about 70 in weight at 1.4e8). Their effect is about 3e-4 of V.

Both are negligible against the effects below. Subtracting with coefficient 1 is the algebraically right choice. Varying
lam from 0.9 to 1.2 moves chi2_const only between 29.8 and 32.5.

**The mean term is the crux. K and c are exactly degenerate.** At all six x, (x^2/D)/(W1/D) = 0.4346, constant to 4
digits, because W1 is proportional to x^2. So K x^2/D is literally 0.793 W1/D: about 0.79 of the measured c is the mean
linear energy, and

    c_corr(K) = c_corr(K_frozen) + 0.4346 (K - 1.8247),   for every x at once.

Fitting K on training V alone, never on kappa, is not circular. Still, any error in K moves all six c by the same
amount, so it is a fully correlated systematic. This is not "0.0006, small next to the 0.0045 gap", as RESULTS_x23 puts
it. The right comparison is with the statistical error of the mean, 0.066 in c (0.0009 in kappa), and the K term is
0.048 in c on that scale.

Training V D/x^2 (16 x >= 2^20) ranges 1.44-2.24, with one outlier at 3.23 (3.4e8): mean 1.825, median 1.705, sd 0.443,
naive se 0.111. The distribution is right-skewed (sums of squares dominated by low zeros), so se is itself uncertain. For
Q0 = 2, the 16-x sample mean is 13 percent below the random-phase theory value (0.160 against 0.1846, AMEND_x15_1).

Sensitivity (own recomputation):

| K choice | K | chi2 M_const | chi2 M_ab2 | weighted c |
|---|---|---|---|---|
| frozen (training mean) | 1.825 | 30.59 | 3.78 | 2.661 +- 0.066 |
| training median | 1.705 | 39.2 | 3.9 | 2.609 |
| pooled training + blind V | 1.858 | 28.4 | 4.0 | 2.675 |
| training x >= 1e8 only | 1.944 | 23.2 | 4.9 | 2.712 |
| blind V only | 1.947 | 23.0 | 4.9 | 2.714 |
| trend in log x extrapolated (slope +0.074 +- 0.058, 1.3 sigma) | 1.973 | 21.6 | 5.3 | 2.725 |
| **K where chi2_const = 16.81 (not rejected)** | **2.069** (+0.244 = 2.2 naive se) | 16.81 | 7.3 | 2.767 |
| K where the race becomes UNDECIDED | 2.147 (+0.32 = 2.9 se) | | | 2.801 |
| K + 13 percent (the Q0 = 2 sample-vs-theory deficit, worst case) | 2.105 | about 15 | about 8 | 2.78 |
| K where weighted c = 3 | about 2.60 | | | 3.0 |

Notes:
* "Don't subtract the mean term" (lam V only) is not an option. It removes 0.79 from c and changes what c means.
* In every scenario M_ab2 keeps chi2 <= 8, because its training fit used the same K. Shifting K shifts training and
  blind together, so a2 moves by 0.4346 dK and M_ab2 tracks the data. The race is therefore a consistency test of
  training against blind at a given K, and is insensitive to K. The absolute test of c = 3 is not.

## 3. Independent recomputation: numbers confirmed

From data/e*, data/l*_2310, hl/hl17_* and diag_th (own code), I reproduce m0, W1, se_T4 and sigma for every PRED to
1e-12, and dev, kappa_c and c_corr per x as tabulated. I get chi2 M_const = 30.59, M_ab2 = 3.78, dchi2 = -26.81,
weighted c = 2.661 +- 0.066 and raw chi2 M_const = 6.47, all identical to verdicts23.txt. The gate holds: sumR relerr
<= 5e-16. D/D_th - 1 is at most 1e-4, which is negligible.

Sigma composition per x is sig_dev2 0.00178 (+) se_T4 0.0011-0.0014 (+) 5e-4|Z-1| (about 3.5e-4) (+) 6.5/sqrt(x)
(about 4e-4), giving 0.0021-0.0023, as registered. The issue is not the per-point sizes (chi2 M_ab2 = 3.78 for 6, and the
spread of c_corr is 0.15 against sigma_c 0.16). The issue is that all terms are treated as independent across x, while
several are common-mode:

| correlated terms added (GLS, 6 x) | chi2 M_const | chi2 M_ab2 |
|---|---|---|
| none (registered) | 30.59 | 3.78 |
| sigma_K 0.111 | 21.6 | 3.8 |
| + common T4 bias 5e-4 + theory 5e-4\|Z-1\| fully correlated | 17.9 | 3.8 |
| + hl17 se scaled x1.25 (true sd/se reached 1.21-1.27 at 2^19 in X17) | 16.2 | 3.3 |
| same with sigma_K 0.15 / 0.20 | 14.1 / 11.8 | 3.3 / 3.3 |

Weighted c including the K common mode: 2.661 +- 0.082 (3 at 4.1 sigma) with sigma_K = 0.111; +- 0.093 (3.6 sigma) at
0.15; +- 0.109 (3.1 sigma) at 0.20.

T4: RESULTS_x23 says a common T4 shift of 0.0045 would be needed to rescue c = 3, and that this is excluded at about
3.5 sigma. To bring chi2_const below 16.81, only 0.00143 is needed (T4 more negative by 0.18 percent of T4). The hl7
vs hl17 comparison (pooled +0.00025 +- 0.00126) does not exclude that: it is 1.1 sigma. The real protection is that hl17
is design-unbiased, its rows were checked exact at 2^26, and its exact-T4 validation offsets are <= 0.0003 +- 0.0002,
though only at 2^16-2^19.

## 4. Circularity with the blind data: none found

* K uses training V only. M_ab2/M_B2/M_c02 and sig_dev2 come from corrected training kappa at the 16 training x, frozen
  in X15's PRED files on 2026-12-17 and copied verbatim. No blind kappa or V entered any constant.
* Forking paths: Q0 = 2310, lam = 1 and G = 1024 were chosen by X15 while looking at training residuals. This affects
  only how well sigma transfers. Both blind sets pass D1/D2 (X15: 0.00286; X23: 0.00174), so sigma is not
  under-estimated per point.
* Model-dependent sigma: sig_dev2 is the scatter about M_ab2. If sig_dev is instead calibrated under H0 (training scatter
  about c = 3: chi2 27 for 16, so x1.30, giving 0.00231), blind chi2_const drops to 21.1. That is still above 16.81.
* Estimator mix: the M_ab2 constants rest on hl7 T4 (training), the blind m0 on hl17. This matters only for the M_ab2
  level, not for the M_const test.
* The dev correction itself shifted the weighted c by -0.054 (raw 2.715 to corrected 2.661 at equal weights). Most of
  the gain in significance comes from the smaller noise (0.0045 to 0.0018), not from a shift. That is the intended
  effect, and D2 confirms it out of sample.

## 5. Caveats with sizes

1. **K (mean linear term) is a common-mode systematic, fully degenerate with c** (dc = 0.4346 dK). Naive sigma_K 0.111
   gives 0.048 in c and moves chi2_const from 30.6 to 21.6. Rejection at 99 percent fails if K_true >= 2.07 (+2.2 naive
   se). The skewed V distribution makes se uncertain, and the Q0 = 2 analogue sat 13 percent below theory. The largest
   caveat. A theory (random-phase) value of K for Q0 = 2310 would settle it.
2. **Correlated systematics treated as independent.** With K, a 5e-4 common T4 term and the theory term made correlated,
   and hl17 se x1.25: chi2_const 16.2, right at the limit of 16.81. Weighted c is 3.1-4.1 sigma from 3, not 5.1.
3. **The T4 shift needed is overstated in RESULTS.** 0.00143 (not 0.0045) breaks the 99 percent rejection. It is not
   excluded by the hl7/hl17 comparison (1.1 sigma), only by hl17's design and small-x exact validation.
4. **Sigma calibrated about M_ab2.** Under an H0 calibration chi2_const is 21.1 (still rejected).
5. **The race is K-invariant but tests training/blind consistency, not c = 3 per se.** M_ab2 wins in every scenario
   (dchi2 >= 8).
6. **Other blind evidence.** X15's 4 blind points (hl7, sigma 0.003) leaned to 3 (chi2 3.09 against 4.38). Pooled post
   hoc over 10 blind x: chi2_const 33.7 against a limit of 23.2, so the conclusion survives, but X23 is not the whole
   story.
7. **Minor:** lam 0.9-1.2 gives chi2 29.8-32.5; the lin grid and dropped prime powers are each below 1e-3 relative;
   D/D_th is below 1e-4. None of these matter.

**Bottom line.** c = 3 is disfavoured at roughly 3-4 sigma after correlated systematics, and M_ab2 robustly beats
M_const. The registered "REJECTED (chi2 30.59)" is correct by the letter of the registered rule. Its margin rests on K
being right to within about 2 of its naive standard errors, and the report should say so.
