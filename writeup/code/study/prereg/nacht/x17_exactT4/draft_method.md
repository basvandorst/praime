## 2. Faster T4 (goal 2): hl17

Exact T4 costs about x^2/8 table products (2^19: 3.5 min; 5.4e8: about 3.6e16, out of reach), and the
Ramanujan/Fejer expansion does not converge usefully (each odd squarefree q contributes a bounded periodic Fejer term
of size about 4^omega(q) S(h)^2, and the -Y log Y deficit is a collective effect of all q up to Y), so no exact shortcut
was found. The gain came from variance reduction, found on the exact populations 2^16..2^19:

* The per-row residual of hl7's model is not noise. It is dominated by [3|j] and [5|j] times smooth functions of Y/x
  (autocorrelation of the residual in j: -0.27 at lag 1, 0.60 at lag 3, 0.84 at lag 15, 0.89 at lag 105; the [3|j]
  shift changes sign across the j range, so a constant [3|j] feature cannot absorb it). Reading: Fejer terms of large
  moduli q = 3q', 5q' have periods in Y comparable to x.
* hl7 fits y = r/v unweighted, although the estimator error is in r = v y units, so the fit is dominated by the cheap,
  irrelevant small-Y rows. Fitting in r units (weights v^2) alone gives 2.5x; adding [p|j] x Legendre(Y/x)
  interactions for p = 3, 5, 7 gives 3.8-4.0x on the exact populations. More features (degree 8, primes to 13) add 1-2%.
* hl17 keeps hl7's rows and stratification and replaces the estimator by an 8-fold cross-fitted weighted GREG with 24
  features (exactly design-unbiased: the coefficients used for a sample never see it). Seeding by splitmix64.

Validation (all before registration except where stated):

| x | K | estimator | mean offset from exact (kappa) | true sd | mean reported se | true sd / se |
|---|---|---|---|---|---|---|
| 65536 | 1024 | hl7 GREG | +0.00036 +- 0.00085 | 0.00539 | 0.00518 | 1.04 |
| 65536 | 1024 | hl17 full-sample | +0.00018 +- 0.00020 | 0.00129 | 0.00136 | 0.94 |
| 65536 | 1024 | hl17 cross-fit (primary) | -0.00003 +- 0.00021 | 0.00135 | 0.00147 | 0.92 |
| 131072 | 1024 | hl7 GREG | +0.00099 +- 0.00081 | 0.00514 | 0.00505 | 1.02 |
| 131072 | 1024 | hl17 full-sample | +0.00063 +- 0.00024 | 0.00154 | 0.00134 | 1.16 |
| 131072 | 1024 | hl17 cross-fit (primary) | +0.00034 +- 0.00024 | 0.00151 | 0.00145 | 1.04 |
| 262144 | 1024 | hl7 GREG | -0.00047 +- 0.00069 | 0.00439 | 0.00480 | 0.92 |
| 262144 | 1024 | hl17 full-sample | +0.00018 +- 0.00020 | 0.00129 | 0.00132 | 0.97 |
| 262144 | 1024 | hl17 cross-fit (primary) | -0.00004 +- 0.00020 | 0.00127 | 0.00145 | 0.88 |
| 524288 | 1024 | hl7 GREG | +0.00066 +- 0.00078 | 0.00493 | 0.00471 | 1.05 |
| 524288 | 1024 | hl17 full-sample | +0.00027 +- 0.00026 | 0.00164 | 0.00129 | 1.27 |
| 524288 | 1024 | hl17 cross-fit (primary) | +0.00003 +- 0.00027 | 0.00172 | 0.00143 | 1.21 |

Same-sample se ratio (hl7 estimator / hl17 cf, K = 1024): 3.7 (2^16), 3.5 (2^17), 3.3 (2^18), 3.3 (2^19), 3.05 (2^24),
2.85 (2^26), and the production runs below. In true-sd terms at 2^16..2^19: 4.0, 3.4, 3.5, 2.9.
