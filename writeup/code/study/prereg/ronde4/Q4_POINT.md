# Q4 pointwise: four-tuple Hardy-Littlewood over F2[t]

Pointwise test of

    N4(n;h,k) = #{ f monic, deg f = n : f, f+h, f+k, f+h+k all irreducible }
              = S4(h,k) * I(n)^4 / 2^(3n) + error

for n = 22 and n = 24, with the normalised error

    Z4 = n^2 (N4 - prediction) / 2^(n/2).

Scope: pointwise only. No aggregate sum over all pairs, no DP.

## Verdict up front

| quantity | n = 22 | n = 24 | registered bound | result |
|---|---|---|---|---|
| pairs (distinct triples {h,k,h+k}) | 326 | 326 | >= 200 | ok |
| max abs Z4 | **66.74** | **67.49** | <= 40 | **FAIL** |
| rms abs Z4 | **20.04** | **17.63** | <= 12 | **FAIL** |
| mean Z4 | +1.49 | +1.56 | - | no bias |
| median abs Z4 | 12.51 | 11.32 | - | - |
| min / max Z4 | -66.74 / +57.36 | -39.40 / +67.49 | - | - |

Both registered bounds fail, by a factor of about 1.5-1.7, at both n.

The failure is **not** a failure of the conjecture and **not** a failure of the
registered *exponents*. The prediction is unbiased (sum N4 / sum prediction =
1.0034 at n = 22 and 1.0021 at n = 24) and the registered exponents n^2 and
2^(n/2) are confirmed by the scaling fit. What the registered Z4 omits is a
factor sqrt(S4): see "Why the rule fails" below. With that factor restored the
error is a clean, n-independent, near-Gaussian quantity of rms 1.70-1.93.

## 1. The three cases of nu_P, confirmed from the definition

{0, h, k, h+k} is exactly the F2-span of h and k (two dimensional when the four
values are distinct). Reduction mod P is F2-linear, so the image in F2[t]/P is a
subspace of dimension 0, 1 or 2 and nu_P is 1, 2 or 4 only.

- nu_P = 1 iff the image is {0}, i.e. P | h and P | k (hence P | h+k): P divides all three of h, k, h+k.
- nu_P = 2 iff the image is one dimensional, i.e. exactly one of h, k, h+k is 0 mod P.
- nu_P = 4 iff P divides none of h, k, h+k.

"P divides exactly two of h, k, h+k" is impossible: any two of the three force
the third. Verified exhaustively in `q4pnu.py` for all h, k < 256 with h != k against every
irreducible P of degree <= 5: the only observed (nu, number of h,k,h+k divisible)
pairs are (1,3), (2,1), (4,0). `q4point nu h k` prints the same per-prime table
for one pair.

Note for the task statement: the question "does t^2+t+1 divide one or two of the
three" has the answer **one or three**, never two.

Local factors used:

| nu_P | factor (1 - nu_P/\|P\|)/(1 - 1/\|P\|)^4 |
|---|---|
| 1 | (1 - 1/\|P\|)^-3 |
| 2 | (1 - 2/\|P\|)/(1 - 1/\|P\|)^4 |
| 4 | (1 - 4/\|P\|)/(1 - 1/\|P\|)^4 |

Admissibility. For deg P = 1 (P = t, P = t+1) only nu in {1,2} can occur since
|P| = 2 bounds the number of residues; nu = 2 gives the factor 0, so S4 = 0
unless t | h, t | k, (t+1) | h, (t+1) | k, i.e. t(t+1) | h and t(t+1) | k. For
P = t^2+t+1 (the unique irreducible of degree 2) nu = 4 gives the factor
(1 - 4/4) = 0, so S4 = 0 unless t^2+t+1 divides at least one of h, k, h+k. Both
as stated in the task.

Consequence: the two degree-1 primes always contribute 8 * 8 = 64, and
P = t^2+t+1 contributes either 0.5/0.75^4 = 1.5802469 (nu = 2) or
1/0.75^3 = 2.3703704 (nu = 1). The smallest possible S4 for an admissible pair is
therefore 64 * 1.5802469 * C3 = 63.105681, and that value is actually attained in
the data (min S4 over all 652 measured pairs = 63.1057).

## 2. The tail constant

    C3 = prod over monic irreducible P with deg P >= 3 of (1 - 4/|P|)/(1 - 1/|P|)^4
       = prod over d >= 3 of [ (1 - 4*2^-d) / (1 - 2^-d)^4 ] ^ I(d)

**C3 = 0.623969749086** (12 digits; 0.6239697490864215735425809756548166 to 34).

Computed in `q4ptail.py` with Python `decimal` at 400-digit working precision:
I(d) from the exact Moebius formula I(d) = (1/d) sum_{e|d} mu(e) 2^(d/e), the
logarithm of each local factor summed over 3 <= d <= dmax, then exponentiated.
Convergence (log terms behave as -6 * 2^-d / d, so the tail beyond dmax is about
6 * 2^-dmax / dmax):

| dmax | C3 |
|---|---|
| 40 | 0.62396974908650273076 |
| 60 | 0.62396974908642157359 |
| 100 | 0.62396974908642157354258097565485 |
| 200 | 0.62396974908642157354258097565482 |
| 400 | 0.62396974908642157354258097565482 |

Stable from dmax = 100 onward at 30 digits. (At 60-digit working precision the
dmax = 200 and 400 values are garbage, because 1 - 4*2^-200 rounds to 1 and the
resulting rounding noise is multiplied by I(200) ~ 8e57. The 400-digit run is the
correct one.)

S4 is then assembled as

    S4 = 64
       * [factor for t^2+t+1, from the nu case]
       * C3
       * prod over P | h k (h+k), deg P >= 3, of  factor_nu(P) / factor_4(P)

with factor_nu/factor_4 = (1-1/|P|)/(1-4/|P|) when P divides all three and
(1-2/|P|)/(1-4/|P|) when P divides exactly one.

## 3. Code and validation

Files (all prefixed `q4p`):

| file | role |
|---|---|
| `q4point.c` / `q4point` | bitset sieve, N4 counter, S4, modes `nu`, `brute`, `ksum`, `pairs` |
| `q4ptail.py` | the constant C3 |
| `q4pnu.py` | exhaustive check of the three nu_P cases |
| `q4pscheck.py` | independent S4 by enumerating primes and counting residues |
| `q4pgen.py` | admissible pair generation with coverage by category |
| `q4panalyse.py` | statistics, histograms, scaling fit, correlations |
| `fit.pairs`, `main22.pairs`, `main24.pairs` | the pair sets |
| `q4p_fit{16,18,20,22,24}.txt`, `q4p_main{22,24}.txt` | raw per-pair data |
| `q4p_analysis.txt` | full analysis output |
| `q4p_zws.txt` | the n^2 I^2 / 2^(2n) factor and the Z4 / sqrt(S4) table |

The sieve and the `xorperm` XOR-shift permutation are taken from `f2twin.c` /
`kappa.c` unchanged. N4 is

    N4(h,k) = sum over words w of popcount( B[w]
                                         & xorperm(B[w ^ h>>6], h&63)
                                         & xorperm(B[w ^ k>>6], k&63)
                                         & xorperm(B[w ^ m>>6], m&63) ),  m = h^k

Runtime: all 326 pairs at n = 24 in about 0.8 s.

### 3a. Irreducible counts

Exact match on every requested value:

    I(16)=4080  I(18)=14532  I(20)=52377  I(22)=190557  I(24)=698870  I(26)=2580795

and I(12) = 335, I(14) = 1161 from the brute-force runs.

### 3b. Direct loop against the bitset counter (n = 12 and n = 14)

`q4point brute n h k ...` counts N4 by looping over all 2^n monic f and testing
each of f, f+h, f+k, f+h+k by trial division, with no reference to the bitset.
All 19 comparisons agree exactly.

n = 12: (18,6) 16=16, (6,18) 16=16, (1,2) 0=0, (3,5) 0=0, (42,70) 0=0,
(6,36) 16=16, (2,7) 0=0, (126,24) 16=16, (20,18) 16=16.

n = 14, same pairs: 32, 32, 0, 0, 0, 32, 0, 20, 32, all matching.

n = 14, ten random higher-degree admissible pairs (deg h, deg k up to 13), brute
= bitset in every case:

| h | k | brute | bitset |
|---|---|---|---|
| 3920 | 4468 | 28 | 28 |
| 1726 | 2806 | 48 | 48 |
| 7860 | 330 | 32 | 32 |
| 6588 | 646 | 24 | 24 |
| 3694 | 7164 | 80 | 80 |
| 306 | 5040 | 76 | 76 |
| 6240 | 1424 | 40 | 40 |
| 430 | 934 | 36 | 36 |
| 864 | 1134 | 84 | 84 |
| 924 | 6518 | 60 | 60 |

### 3c. Sum over k against the twin counter

For fixed h, summing over *all* k in [0, 2^n) gives, for each f with f and f+h
irreducible, the number of g = f+k with g and g+h irreducible, which is T(h)
independently of f. Hence

    sum over all k of N4(n;h,k) = T(h)^2,
    sum over k not in {0,h} of N4(n;h,k) = T(h)^2 - 2 T(h).

Both identities hold exactly in all 12 runs (h = 6, 18, 126, 3920 at n = 12, 14, 16),
difference 0 in every case. Example, n = 16, h = 18: T = 1302, T^2 = 1695204,
sum_k N4 = 1695204, difference 0; N4(h,0) = N4(h,h) = 1302; sum over k != 0,h =
1692600 = T^2 - 2T.

The twin counts T(h) are reproduced by the pre-existing `f2twin.c` binary:
`./f2twin 16 7` gives T(6) = 828, T(18) = 1302, T(126) = 1310, identical to the
values `q4point ksum` computes.

### 3d. Symmetry of the triple (checked at n = 24)

N4 and S4 depend only on the set {h, k, h+k}, not on which two of the three are
named h and k. All 6 orderings of 60 triples at n = 24 give identical N4 and
identical S4: 60 groups checked, 0 mismatches.

### 3e. N4 is a multiple of 4

If f is counted then so are f+h, f+k, f+h+k (same coset of the span), so
N4 = 0 mod 4 always. Holds for all 892 rows of measured data, 0 violations.

### 3f. S4 against an independent route

`q4pscheck.py` computes S4 by the opposite route: it enumerates **every**
irreducible P of degree <= 14, counts |{0, h mod P, k mod P, (h+k) mod P}|
directly to get nu_P, multiplies (1 - nu_P q)/(1 - q)^4 at 200-digit precision,
and multiplies the tail over deg P >= 15. No factoring, no case analysis, no
shared code with the C version.

- 48-pair fit set: max relative difference **5.58e-13**.
- 333 pairs from the n = 22 and n = 24 main sets with max(deg h, deg k) <= 14
  (the range the enumerator covers), plus the two extreme pairs: max relative
  difference **6.31e-13**.

Nothing in the validation chain failed.

## 4. Pair sets

Admissible pairs are built as h = t(t+1)*a, k = t(t+1)*b (so t(t+1) | gcd, which
admissibility forces), with (h,k) rejected unless t^2+t+1 divides at least one of
h, k, h+k. Generation is stratified over four degree bands and, within each band,
over the categories: t^2+t+1 | h only, | k only, | (h+k) only, | all three, and
separately pairs built with a forced shared irreducible factor of degree 3-6 in
both a and b. Pairs are de-duplicated **by the triple {h, k, h+k}**, because
(h,k), (k,h), (h,h+k), ... all describe the same four-tuple and would otherwise
be counted repeatedly.

| set | n | distinct triples | max(deg h, deg k) | t^2+t+1 divides one / all three | gcd has a prime factor of deg >= 3 |
|---|---|---|---|---|---|
| main22 | 22 | 326 | 4 .. 21 | 270 / 56 | 142 |
| main24 | 24 | 326 | 4 .. 23 | 272 / 54 | 143 |
| fit | 16,18,20,22,24 | 48 | 3 .. 14 | - | - |

S4 range over the main sets: 63.1057 to 248.4786 (n = 22), 63.1057 to 256.5744
(n = 24); mean 103.96 and 106.43.

## 5. Results at n = 22 and n = 24

Full per-pair data: `q4p_main22.txt`, `q4p_main24.txt` (columns
`n h k degh degk degsum N4 S4 pred Z4 c2 cfdeg`, where `c2` is the number of
h, k, h+k divisible by t^2+t+1 and `cfdeg` is deg gcd(h,k); `cfdeg` = 2 means the
gcd is exactly t(t+1), `cfdeg` >= 5 forces a common prime factor of degree >= 3).
`W` in the extract below is the scale-free error of section 7.

### Representative extract

**n = 22** (18 of 326 rows: three each from five degree bands, plus the three largest |Z4|)

| h | k | deg h | deg k | deg gcd | c2 | N4 | S4 | prediction | Z4 | W |
|---|---|---|---|---|---|---|---|---|---|---|
| 10 | 60 | 3 | 5 | 3 | 1 | 1068 | 63.1057 | 1127.69 | -14.11 | -1.78 |
| 12 | 54 | 3 | 5 | 2 | 1 | 1632 | 94.6585 | 1691.53 | -14.07 | -1.45 |
| 10 | 80 | 3 | 6 | 3 | 1 | 1120 | 63.1057 | 1127.69 | -1.82 | -0.23 |
| 368 | 354 | 8 | 8 | 2 | 1 | 1752 | 101.4198 | 1812.35 | -14.26 | -1.42 |
| 430 | 404 | 8 | 8 | 2 | 1 | 2804 | 152.1298 | 2718.53 | +20.20 | +1.64 |
| 456 | 288 | 8 | 8 | 4 | 1 | 2512 | 141.9878 | 2537.29 | -5.98 | -0.50 |
| 2412 | 12608 | 11 | 13 | 9 | 1 | 1644 | 99.3914 | 1776.11 | -31.22 | -3.13 |
| 2496 | 14340 | 11 | 13 | 7 | 1 | 2156 | 118.3232 | 2114.41 | +9.83 | +0.90 |
| 2646 | 8860 | 11 | 13 | 7 | 1 | 1540 | 84.2286 | 1505.15 | +8.24 | +0.90 |
| 60486 | 1906724 | 15 | 20 | 2 | 1 | 1720 | 101.4268 | 1812.48 | -21.86 | -2.17 |
| 63438 | 2084064 | 15 | 20 | 3 | 1 | 1544 | 81.7112 | 1460.16 | +19.81 | +2.19 |
| 49758 | 3417542 | 15 | 21 | 13 | 1 | 2536 | 142.6217 | 2548.62 | -2.98 | -0.25 |
| 3112530 | 1371666 | 21 | 20 | 2 | 1 | 1784 | 98.2954 | 1756.52 | +6.49 | +0.66 |
| 3781020 | 1796272 | 21 | 20 | 4 | 1 | 1124 | 64.2689 | 1148.47 | -5.78 | -0.72 |
| 2193218 | 2636806 | 21 | 21 | 8 | 3 | 1756 | 95.6202 | 1708.71 | +11.17 | +1.14 |
| 594 | 1518 | 9 | 10 | 7 | 1 | 1832 | 118.3232 | 2114.41 | -66.74 | -6.14 |
| 166 | 130 | 7 | 7 | 4 | 3 | 2780 | 141.9878 | 2537.29 | +57.36 | +4.82 |
| 258 | 456 | 8 | 8 | 5 | 1 | 3188 | 165.6524 | 2960.18 | +53.84 | +4.19 |

**n = 24** (18 of 326 rows, same selection rule)

| h | k | deg h | deg k | deg gcd | c2 | N4 | S4 | prediction | Z4 | W |
|---|---|---|---|---|---|---|---|---|---|---|
| 12 | 54 | 3 | 5 | 2 | 1 | 4608 | 94.6585 | 4781.74 | -24.43 | -2.51 |
| 10 | 80 | 3 | 6 | 3 | 1 | 3148 | 63.1057 | 3187.82 | -5.60 | -0.71 |
| 10 | 66 | 3 | 6 | 2 | 1 | 3736 | 73.6233 | 3719.13 | +2.37 | +0.28 |
| 278 | 270 | 8 | 8 | 2 | 1 | 4156 | 85.8938 | 4338.98 | -25.73 | -2.78 |
| 284 | 414 | 8 | 8 | 2 | 1 | 5316 | 101.4198 | 5123.29 | +27.10 | +2.69 |
| 294 | 330 | 8 | 8 | 3 | 1 | 4032 | 78.8821 | 3984.78 | +6.64 | +0.75 |
| 3746 | 5312 | 11 | 12 | 2 | 1 | 4916 | 95.7854 | 4838.66 | +10.88 | +1.11 |
| 3826 | 5130 | 11 | 12 | 4 | 3 | 4908 | 102.7045 | 5188.18 | -39.40 | -3.89 |
| 2052 | 11206 | 11 | 13 | 2 | 1 | 3576 | 72.4801 | 3661.38 | -12.01 | -1.41 |
| 166300 | 1962878 | 17 | 20 | 7 | 1 | 3856 | 74.6165 | 3769.30 | +12.19 | +1.41 |
| 181518 | 1728036 | 17 | 20 | 4 | 3 | 5716 | 113.1129 | 5713.97 | +0.29 | +0.03 |
| 259286 | 1314402 | 17 | 20 | 7 | 1 | 6360 | 121.4993 | 6137.61 | +31.27 | +2.84 |
| 13461562 | 7355492 | 23 | 22 | 8 | 1 | 3424 | 68.8401 | 3477.50 | -7.52 | -0.91 |
| 10722954 | 12157444 | 23 | 23 | 8 | 1 | 3596 | 72.7490 | 3674.96 | -11.10 | -1.30 |
| 15873194 | 11575888 | 23 | 23 | 2 | 1 | 7064 | 135.5483 | 6847.31 | +30.47 | +2.62 |
| 144 | 6212 | 7 | 12 | 5 | 3 | 13032 | 248.4786 | 12552.06 | +67.49 | +4.28 |
| 166 | 464 | 7 | 8 | 5 | 1 | 5960 | 110.4349 | 5578.69 | +53.62 | +5.11 |
| 202 | 442 | 7 | 8 | 5 | 1 | 5960 | 110.4349 | 5578.69 | +53.62 | +5.11 |

(The last two rows are genuinely different triples, {166,464,374} and
{202,442,368}, that happen to share both S4 and N4.)

### Histogram of Z4, n = 22 (326 pairs)

```
  < -40.0       5
    -40.0..  -35.0     3 ###
    -35.0..  -30.0     7 #######
    -30.0..  -25.0     8 ########
    -25.0..  -20.0    18 ##################
    -20.0..  -15.0    22 ######################
    -15.0..  -10.0    33 #################################
    -10.0..   -5.0    30 ##############################
     -5.0..   +0.0    36 ####################################
     +0.0..   +5.0    38 ######################################
     +5.0..  +10.0    24 ########################
    +10.0..  +15.0    24 ########################
    +15.0..  +20.0    23 #######################
    +20.0..  +25.0    14 ##############
    +25.0..  +30.0    10 ##########
    +30.0..  +35.0    11 ###########
    +35.0..  +40.0     5 #####
  >=40.0       15
```

### Histogram of Z4, n = 24 (326 pairs)

```
    -40.0..  -35.0     3 ###
    -35.0..  -30.0     6 ######
    -30.0..  -25.0    13 #############
    -25.0..  -20.0    18 ##################
    -20.0..  -15.0    16 ################
    -15.0..  -10.0    28 ############################
    -10.0..   -5.0    31 ###############################
     -5.0..   +0.0    38 ######################################
     +0.0..   +5.0    40 ########################################
     +5.0..  +10.0    34 ##################################
    +10.0..  +15.0    32 ################################
    +15.0..  +20.0    22 ######################
    +20.0..  +25.0    15 ###############
    +25.0..  +30.0    11 ###########
    +30.0..  +35.0    10 ##########
    +35.0..  +40.0     2 ##
  >=40.0        7
```

Both histograms are symmetric and unimodal, with no heavy tail: at n = 22,
|Z4| > 40 is 2.00 standard deviations and happens 20 times out of 326, against
15.0 expected for a Gaussian of the same rms; at n = 24 it is 2.27 standard
deviations and happens 7 times against 7.6 expected. The excess over the registered
bound is a scale problem, not an outlier problem.

## 6. Scaling fit

A fixed set of 48 pairs (max(deg h, deg k) <= 14, so the same pairs are legal at
every n) measured at n = 16, 18, 20, 22, 24:

| n | rms abs(N4-pred) | mean abs(N4-pred) | median abs(N4-pred) | rms abs Z4 | mean N4 |
|---|---|---|---|---|---|
| 16 | 18.605 | 15.092 | 14.812 | 18.605 | 112.2 |
| 18 | 28.144 | 21.106 | 18.606 | 17.810 | 276.5 |
| 20 | 41.135 | 34.744 | 32.920 | 16.068 | 701.2 |
| 22 | 83.624 | 67.018 | 59.530 | 19.763 | 1920.8 |
| 24 | 129.289 | 101.560 | 88.785 | 18.181 | 5498.1 |

Fits of log of the error against n:

| model | fitted exponent |
|---|---|
| error ~ 2^(alpha n), rms | alpha = **0.3582** +- 0.0225 |
| error ~ 2^(alpha n), mean | alpha = 0.3584 +- 0.0212 |
| error ~ 2^(alpha n), median | alpha = 0.3422 +- 0.0258 |
| error ~ 2^(alpha n) n^beta, both free | alpha = 0.7551, beta = -5.4386 |
| error ~ 2^(alpha n) n^-2 (registered beta) | alpha = **0.5042** +- 0.0198 |

Read these carefully. The one-parameter exponent 0.3582 is **not** evidence
against 2^(n/2): data that really behaves as 2^(n/2) / n^2 over the window
n = 16..24 would be reported by a pure 2^(alpha n) fit as

    alpha_effective = 0.5 - 2 (log 24 - log 16) / (8 log 2) = 0.3538,

and 0.3582 +- 0.0225 sits right on that. Conversely, dividing out the registered
n^-2 first gives alpha = 0.5042 +- 0.0198, i.e. **the registered 2^(n/2) is
confirmed to within 2%**. The two-parameter fit (alpha = 0.755, beta = -5.44)
should not be believed: with only five n values, n and log n are nearly
collinear over 16..24, so alpha and beta are individually unidentifiable while
their combination along the data range is pinned. The observable fact is that
rms abs Z4 is flat in n (18.6, 17.8, 16.1, 19.8, 18.2), and the sampling error of
an rms over 48 samples is about rms/sqrt(96) = 1.9, so the variation is noise.

**Conclusion on the exponents: the registered normalisation n^2 / 2^(n/2) is the
right shape. Only the registered magnitude thresholds are wrong.**

## 7. Why the rule fails, and the normalisation that works

Because n I(n) = 2^n + O(2^(n/2)), the factor

    n^2 I(n)^2 / 2^(2n) = 0.9922, 0.9957, 0.9980, 0.9990, 0.9995  (n = 16..24)

is essentially 1, and therefore, to within 0.1% at n = 22 and 24,

    Z4 = sqrt(S4) * W,     W = (N4 - prediction) / sqrt(prediction).

So Z4 is not a scale-free statistic: it carries a factor sqrt(S4), which for an
admissible pair is at least sqrt(63.1057) = 7.94 and runs up to 16.0 in the data.
With W of rms about 1.8 that forces rms abs Z4 of about 1.8 * sqrt(mean S4) ~ 18,
which is exactly what is measured. A bound of rms abs Z4 <= 12 would require
rms W <= 1.2, i.e. an error *below* the Poisson scale of the count.

The scale-free statistic behaves beautifully:

| set | pairs | mean W | rms W | max abs W | corr(abs W, S4) | corr(abs W, deg h) |
|---|---|---|---|---|---|---|
| fit, n = 16 | 48 | +0.482 | 1.830 | 4.413 | -0.030 | -0.074 |
| fit, n = 18 | 48 | +0.554 | 1.705 | 4.783 | +0.049 | -0.147 |
| fit, n = 20 | 48 | -0.213 | 1.568 | 3.393 | -0.098 | -0.201 |
| fit, n = 22 | 48 | -0.355 | 1.912 | 4.993 | +0.014 | +0.139 |
| fit, n = 24 | 48 | +0.420 | 1.700 | 4.556 | +0.223 | +0.094 |
| main, n = 22 | 326 | +0.119 | 1.929 | 6.142 | +0.111 | +0.055 |
| main, n = 24 | 326 | +0.150 | 1.702 | 5.530 | +0.036 | -0.038 |

rms W is flat in n at about 1.8, so the variance of N4 is about 3.3 times the
Poisson variance of the count (mean W^2 = 3.715 at n = 22, 2.895 at n = 24,
3.305 pooled). The pooled histogram of W over the 652 main-set pairs is
symmetric, unimodal and close to Gaussian with sd 1.819:

```
  < -6.0        1
     -5.0..   -4.5     1 #
     -4.5..   -4.0     3 ###
     -4.0..   -3.5     6 ######
     -3.5..   -3.0    15 ###############
     -3.0..   -2.5    15 ###############
     -2.5..   -2.0    30 ##############################
     -2.0..   -1.5    52 ####################################################
     -1.5..   -1.0    57 #########################################################
     -1.0..   -0.5    64 ################################################################
     -0.5..   +0.0    71 ######################################################################
     +0.0..   +0.5    76 ######################################################################
     +0.5..   +1.0    65 #################################################################
     +1.0..   +1.5    50 ##################################################
     +1.5..   +2.0    46 ##############################################
     +2.0..   +2.5    29 #############################
     +2.5..   +3.0    31 ###############################
     +3.0..   +3.5    16 ################
     +3.5..   +4.0    10 ##########
     +4.0..   +4.5     6 ######
     +4.5..   +5.0     3 ###
     +5.0..   +5.5     4 ####
     +5.5..   +6.0     1 #
```

Registered and fitted normalisation side by side, as required:

| statistic | n = 22 rms / max | n = 24 rms / max | comment |
|---|---|---|---|
| registered Z4 = n^2 (N4-pred)/2^(n/2) | 20.04 / 66.74 | 17.63 / 67.49 | fails the 12 / 40 bounds |
| Z4 / sqrt(S4) (= W to 0.1%) | 1.928 / 6.136 | 1.702 / 5.527 | flat in n, no S4 dependence left |
| W = (N4-pred)/sqrt(pred) | 1.929 / 6.142 | 1.702 / 5.530 | same thing, computed directly |

I am not changing the registered normalisation to make the test pass. The
registered values stand as measured (FAIL on both bounds, at both n). What the
data shows is that the registered *exponents* are right and the registered
*constants* 12 and 40 were set as if Z4 were scale-free, which it is not: the
missing sqrt(S4) accounts for the whole discrepancy. An equivalent registered
rule with the S4 factor restored, say max abs(Z4/sqrt(S4)) <= 7 and
rms abs(Z4/sqrt(S4)) <= 2.5, would pass comfortably at both n.

## 8. Does the error correlate with anything?

Pooled over the 652 main-set pairs at n = 22 and 24, unless stated.

**With S4: yes for Z4, no for the error itself.**

| correlation | n = 22 | n = 24 | pooled |
|---|---|---|---|
| corr(Z4, S4) | +0.135 | +0.013 | +0.074 |
| corr(abs Z4, S4) | +0.304 | +0.241 | +0.268 |
| corr(abs Z4, sqrt S4) | +0.304 | +0.242 | +0.269 |
| corr(W, S4) | - | - | +0.058 |
| corr(abs W, S4) | +0.111 | +0.036 | +0.070 |

The signed error has no correlation with S4. The *magnitude* of Z4 correlates
with S4 at +0.27, and that correlation is entirely the sqrt(S4) factor of section
7: after dividing it out it collapses to +0.07, which for 652 samples of a
half-normal (whose own coefficient of variation is 0.76) is not meaningfully
different from zero. So: the error scales as sqrt(S4), i.e. as the square root of
the prediction, and has no further dependence on S4.

**With deg h: no.**

| correlation | n = 22 | n = 24 | pooled |
|---|---|---|---|
| corr(Z4, deg h) | +0.032 | -0.071 | -0.020 |
| corr(abs Z4, deg h) | +0.064 | -0.041 | +0.006 |
| corr(abs Z4, max(deg h, deg k)) | +0.072 | -0.050 | +0.003 |
| corr(abs W, deg h) | - | - | +0.003 |

By degree band (pooled, W):

| max(deg h, deg k) | pairs | mean W (s.e.) | rms W |
|---|---|---|---|
| 0..7 | 76 | +0.204 (0.188) | 1.635 |
| 8..11 | 205 | +0.177 (0.136) | 1.947 |
| 12..15 | 148 | +0.096 (0.147) | 1.789 |
| 16..19 | 130 | +0.114 (0.158) | 1.796 |
| 20..24 | 93 | +0.071 (0.182) | 1.753 |

No trend; the signs even out and the rms is flat. Pairs with h, k of degree close
to n-1 behave exactly like pairs with h, k of degree 4.

**With how many of h, k, h+k are divisible by t^2+t+1: no, once S4 is divided out.**

The count is 1 or 3, never 2 (section 1). Pooled:

| class | pairs | mean S4 | rms abs Z4 | mean W (s.e.) | rms W |
|---|---|---|---|---|---|
| divides exactly one | 542 | 98.84 | 18.25 | +0.150 (0.078) | 1.812 |
| divides all three | 110 | 136.50 | 21.69 | +0.057 (0.177) | 1.856 |
| corr(abs W, that count) | | | | | +0.013 |

The 19% larger rms abs Z4 in the "all three" class is just its 38% larger mean
S4 (nu = 1 at t^2+t+1 gives 2.370 instead of 1.580). In W the two classes are
indistinguishable: 1.812 against 1.856.

**With a nontrivial common factor of degree >= 3: a weak residual effect, about 2 sigma.**

| gcd(h,k) | pairs | mean S4 | rms abs Z4 | mean W (s.e.) | rms W |
|---|---|---|---|---|---|
| exactly t(t+1) | 175 | 92.96 | 16.25 | +0.020 (0.128) | 1.695 |
| deg 3-4, no prime factor of deg >= 3 | 192 | 106.26 | 18.58 | +0.096 (0.127) | 1.761 |
| has a prime factor of deg >= 3 | 285 | 112.00 | 20.51 | +0.229 (0.114) | 1.928 |

Most of the spread in rms abs Z4 is again the S4 scale. In W a small residual
trend survives: 1.695 -> 1.761 -> 1.928, and corr(abs W, deg gcd) = +0.039. The
standard error of an rms over 175 and 285 samples is about 0.09 and 0.08, so the
end-to-end difference of 0.23 is roughly 1.9 standard errors. I would call this
suggestive, not established: pairs whose shift set shares a prime of degree >= 3
may have a modestly larger error even after the singular series is accounted for,
and that is the one correlation in this test worth re-measuring on a larger
sample. Everything else is flat.

**Bias.** None detectable. sum N4 / sum prediction = 1.0034 (n = 22) and 1.0021
(n = 24); mean Z4 = +1.49 +- 1.11 and +1.56 +- 0.98, i.e. 1.3 and 1.6 standard
errors from zero. The 48-pair fit set wanders more (+5.60, +5.40, -2.12, -3.18,
+4.23 with standard errors of about 2.6) but is consistent with zero over n and
has only 48 samples.
