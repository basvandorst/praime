# X20 results: biases between consecutive primes, blind windows at 1e13 to 1e17

Agent X20, 2026-12-18. Registration REGISTRATION_x20.md (+ PREDICTIONS_x20.json), sha256 in REGISTRATION_x20.sha256, written and set read-only at 01:24:53 UTC. The blind windows were sieved afterwards: 1e13 finished 01:26:38, 1e14 01:27:54, 1e15 01:29:16, 1e16 01:30:46, 1e17 01:32:40 UTC (file mtimes in data/).

## 1. In short
* The registered primary prediction **HLc** (mine) is the Hardy-Littlewood heuristic of Lemke Oliver and Soundararajan (LOS) evaluated to **all orders**, keeping the singular-series terms with three or more points that LOS discard. It has no fitted constants. Over 25 blind cases (5 windows x q = 3, 4, 5, 7, 8; about 1.0 to 1.3e9 consecutive pairs per window) its RMS error on the bias cells is 1.0e-4 to 5.9e-4. LOS first order (LOS1) misses by 5.0e-3 to 6.9e-2, and the pair-truncated LOS heuristic (PAIRinf) by 2.0e-3 to 1.1e-2.
* Verdicts: R1 PASS, **R2 FAIL**, R3 PASS, R4 PASS (25/25), R5 PASS (25/25), R6 PASS (25/25), R7 PASS (15/15), R8 (exploratory) PASS.
* What R2's failure means: LOS first order gets the **sign** of the bias wrong in 8 of the 36 cells for q = 7, in every window. That is 40 of 380 cells (89.5%, below the registered 90%). HLc gets those cells right. Example at 1e13, cell (4,1) mod 7: data +0.0908, HLc +0.0913, LOS1 -0.0213.
* Last digit (q = 10, same as q = 5): the share of consecutive primes with the same last digit:
  * at 1e15: data 0.20526, HLc 0.20535, LOS1 0.20906 (null 0.25);
  * at 1e17: 0.20960, 0.20969, 0.21268.
* The LOS paper notes non-oscillating lower-order terms of size about (loglog x/log x)^2 that it does not explain. Here they are accounted for, to within about 1e-4, by the singular-series terms with |A|+|T| >= 3 that LOS discard (section 3). The discarded terms are not negligible: they are the whole second-order effect.

## 2. Predictions: what is the paper's and what is mine
Notation: delta(a,b) = phi(q)^2 N(a,b)/N - 1. L = log y at the window midpoint (local density form).
* **LOS1 (paper)**: delta = c1 loglog y/log y + c2/log y.
  * c1 = (phi/2)(1/phi - [a=b]).
  * c2 comes from the paper's eq. (2.20) with S0^c from their Proposition. I evaluated it numerically (L(0,chi), L(1,chi) by digamma, and A_{q,chi} as a product over primes to 1e7).
  * It reproduces every closed form in the paper. q=3, 4: c2 = -+(1/2)log(2pi/q). q=8: (5log2 - 3logpi)/2, (logpi - log2)/2, (logpi - 3log2)/2. q=12: log(pi/8)/2 and (1/2)log(2pi/9) + (pi/sqrt3)A_{12,chi}. It also satisfies the symmetric identity (1.2), and the row sums vanish. The q=10 and q=5 constants agree after relabelling.
  * Values: q=5, (1,1) -0.3427, (1,2) +1.7606, (1,3) +2.2820, (1,4) -3.7000, (2,1) -1.5322, (2,3) -0.4072, (3,2) +0.6357, (4,1) +3.9284. The others follow from (a,b) -> (-b,-a). Full table: data/los_constants.json. Triples use their r = 3 formula.
* **PAIRinf (paper's heuristic, my evaluation)**: their eq. (maineqn), i.e. D0 + D1 + D2. It keeps all terms with |A|+|T| <= 2, uses exact geometric sums, and takes the singular series S_q({0,h}) exactly. The paper instead plugs in the asymptotic of its Proposition, so this is a close relative of their "unsimplified" curve, not an identical reproduction. I did it in O(h_max) with prefix sums by residue class (src/pairmodel.py).
* **HLc (mine)**: LOS eq. (2.9)-(2.11) to all orders in the inclusion-exclusion.
  * Key observation: that full expression is exactly the expected count in a sieve model. Integers coprime to all primes <= z are "prime" independently with probability rho = 1/(log y prod_{p<=z}(1-1/p)). All k-point correlations of this model equal S_z(H)/log^k y (HL truncated at z), for every k at once.
  * The consecutive-pair weights rho(1-rho)^{j-i-1} are summed exactly by a linear forward recursion over one full period (z = 23: 8.9e8 integers, 1.46e8 survivors; src/model.c).
  * Primes above z are added back at pair level: HLc = SIEVE(z) + PAIR(S_inf) - PAIR(S_z). This works because the factor of a large prime p in a k-point singular series is, to first order, a product of pair factors.
  * Self-consistency checks, using no prime data:
    * HLc moves by at most about 1e-4 (q = 3) between z = 13, 17, 19 and 23, while the uncorrected sieve moves by 1e-3 per step.
    * A 2e9-long stretch reproduces the exact z = 23 period to 1e-7.
* **SIEVE23 triples (mine)**: the same model for triples (p_n, p_{n+1}, p_{n+2}), with no tail correction.

**Next-order term**: I did not get a closed-form 1/log^2 constant. Fitting HLc - LOS1 on 11 heights (L from 18.8 to 39.1) to a (LL/L)^2 + b LL/L^2 + c/L^2 fits to 1e-5, but the coefficients are ill-conditioned. For q=3 (1,1), a = +0.35, b = -5.3, c = +7.0, and the three terms largely cancel. This is an interpolation formula only (src/second_order.py), not an asymptotic constant. What the work does establish numerically: at 1e15 the second-order correction is -0.0062 for q=3 (1,1). That is 10% of the bias, and it comes entirely from the HL terms with three or more points.

## 3. Known-range checks (NOT blind; these set the tolerances)
Sieve gates:
* pi(1e9) = 50847534 and pi(1e10) = 455052511, reproduced.
* Miller-Rabin (12 bases, deterministic for 64 bit) on [1e15-2e6, 1e15-1e6) and [1e17-2e6, 1e17-1e6): 28832 and 25619 primes. All 16 last-digit pair classes are identical to the sieve.
* On each blind window, MR versus the sieve on its first 1e6: 33456, 30892, 28845, 27168 and 25463, all equal.

The counts at 1e9 and 1e10 match the paper's table: pi(1e9; 3, (1,1)) = 11315464 against their 1.132e7.

| window | q | sigma_cell | RMS bias | E_LOS1 | E_PAIRinf | E_SIEVE23 | E_HLc | diag data | diag LOS1 | diag HLc |
|---|---|---|---|---|---|---|---|---|---|---|
| [1e8,2e8] | 3 | 8.7e-04 | 0.1133 | 0.01575 | 0.00532 | 0.00069 | 0.00015 | -0.11334 | -0.09759 | -0.11336 |
| [1e8,2e8] | 4 | 8.7e-04 | 0.1059 | 0.01599 | 0.00643 | 0.00033 | 0.00045 | -0.10594 | -0.08995 | -0.10555 |
| [1e8,2e8] | 5 | 1.7e-03 | 0.2037 | 0.03237 | 0.02067 | 0.00168 | 0.00154 | -0.29372 | -0.25207 | -0.29151 |
| [1e8,2e8] | 7 | 2.6e-03 | 0.2439 | 0.11520 | 0.02872 | 0.00280 | 0.00258 | -0.41208 | -0.37544 | -0.40989 |
| [1e8,2e8] | 8 | 1.7e-03 | 0.1558 | 0.02067 | 0.00670 | 0.00124 | 0.00097 | -0.26744 | -0.23303 | -0.26684 |
| [5e8,6e8] | 3 | 9.0e-04 | 0.1073 | 0.01435 | 0.00501 | 0.00051 | 0.00006 | -0.10730 | -0.09295 | -0.10726 |
| [5e8,6e8] | 4 | 9.0e-04 | 0.1001 | 0.01426 | 0.00566 | 0.00053 | 0.00044 | -0.10006 | -0.08580 | -0.09988 |
| [5e8,6e8] | 5 | 1.8e-03 | 0.1916 | 0.02844 | 0.01804 | 0.00171 | 0.00134 | -0.27740 | -0.24077 | -0.27649 |
| [5e8,6e8] | 7 | 2.7e-03 | 0.2304 | 0.10650 | 0.02560 | 0.00268 | 0.00243 | -0.39213 | -0.35949 | -0.39099 |
| [5e8,6e8] | 8 | 1.8e-03 | 0.1476 | 0.01852 | 0.00624 | 0.00177 | 0.00155 | -0.25350 | -0.22296 | -0.25313 |
| [1e9,2e9] | 3 | 2.9e-04 | 0.1034 | 0.01375 | 0.00514 | 0.00004 | 0.00042 | -0.10344 | -0.08969 | -0.10302 |
| [1e9,2e9] | 4 | 2.9e-04 | 0.0963 | 0.01337 | 0.00540 | 0.00014 | 0.00032 | -0.09625 | -0.08288 | -0.09594 |
| [1e9,2e9] | 5 | 5.8e-04 | 0.1834 | 0.02560 | 0.01619 | 0.00131 | 0.00060 | -0.26668 | -0.23279 | -0.26597 |
| [1e9,2e9] | 7 | 8.7e-04 | 0.2211 | 0.10115 | 0.02302 | 0.00148 | 0.00113 | -0.37892 | -0.34818 | -0.37764 |
| [1e9,2e9] | 8 | 5.8e-04 | 0.1423 | 0.01726 | 0.00557 | 0.00061 | 0.00058 | -0.24445 | -0.21583 | -0.24359 |
| [5e9,6e9] | 3 | 3.0e-04 | 0.0982 | 0.01238 | 0.00458 | 0.00020 | 0.00021 | -0.09820 | -0.08582 | -0.09803 |
| [5e9,6e9] | 4 | 3.0e-04 | 0.0915 | 0.01214 | 0.00488 | 0.00013 | 0.00024 | -0.09154 | -0.07941 | -0.09132 |
| [5e9,6e9] | 5 | 6.0e-04 | 0.1738 | 0.02291 | 0.01448 | 0.00115 | 0.00031 | -0.25393 | -0.22330 | -0.25354 |
| [5e9,6e9] | 7 | 9.0e-04 | 0.2100 | 0.09407 | 0.02000 | 0.00185 | 0.00144 | -0.36310 | -0.33466 | -0.36173 |
| [5e9,6e9] | 8 | 6.0e-04 | 0.1355 | 0.01554 | 0.00521 | 0.00086 | 0.00053 | -0.23279 | -0.20732 | -0.23238 |
| [1e11,1.1e11] | 3 | 1.0e-04 | 0.0885 | 0.01024 | 0.00391 | 0.00001 | 0.00010 | -0.08852 | -0.07828 | -0.08842 |
| [1e11,1.1e11] | 4 | 1.0e-04 | 0.0825 | 0.00993 | 0.00396 | 0.00002 | 0.00012 | -0.08254 | -0.07261 | -0.08242 |
| [1e11,1.1e11] | 5 | 2.0e-04 | 0.1558 | 0.01809 | 0.01147 | 0.00122 | 0.00056 | -0.22995 | -0.20465 | -0.22947 |
| [1e11,1.1e11] | 7 | 3.0e-04 | 0.1892 | 0.08238 | 0.01571 | 0.00109 | 0.00073 | -0.33163 | -0.30794 | -0.33050 |
| [1e11,1.1e11] | 8 | 2.0e-04 | 0.1229 | 0.01271 | 0.00422 | 0.00058 | 0.00028 | -0.21122 | -0.19053 | -0.21081 |
| [1e12,1.01e12] | 3 | 1.1e-04 | 0.0825 | 0.00907 | 0.00360 | 0.00024 | 0.00018 | -0.08249 | -0.07343 | -0.08232 |
| [1e12,1.01e12] | 4 | 1.1e-04 | 0.0770 | 0.00874 | 0.00353 | 0.00020 | 0.00019 | -0.07696 | -0.06822 | -0.07678 |
| [1e12,1.01e12] | 5 | 2.1e-04 | 0.1445 | 0.01543 | 0.00987 | 0.00105 | 0.00039 | -0.21445 | -0.19255 | -0.21413 |
| [1e12,1.01e12] | 7 | 3.2e-04 | 0.1760 | 0.07515 | 0.01313 | 0.00105 | 0.00077 | -0.31125 | -0.29048 | -0.31028 |
| [1e12,1.01e12] | 8 | 2.1e-04 | 0.1149 | 0.01116 | 0.00377 | 0.00055 | 0.00030 | -0.19759 | -0.17958 | -0.19713 |

(E_X = RMS over cells of delta_X - delta_data. "diag" = mean diagonal delta.)

## 4. Blind results (registered rules)
gates (MR count, sieve count) on [X, X+1e6): {'1e13': (33456, 33456), '1e14': (30892, 30892), '1e15': (28845, 28845), '1e16': (27168, 27168), '1e17': (25463, 25463)}
| window | q | pairs | sigma_cell | RMS bias | E_LOS1 | E_PAIRinf | E_HLc | tol R4 | diag data | diag LOS1 | diag PAIRinf | diag HLc |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1e13 | 3 | 1.336e+09 | 5.5e-05 | 0.07713 | 0.00801 | 0.00324 | 0.00016 | 5.0e-04 | -0.07713 | -0.06912 | -0.07389 | -0.07697 |
| 1e13 | 4 | 1.336e+09 | 5.5e-05 | 0.07194 | 0.00763 | 0.00304 | 0.00010 | 5.0e-04 | -0.07194 | -0.06432 | -0.06890 | -0.07185 |
| 1e13 | 5 | 1.336e+09 | 1.1e-04 | 0.13479 | 0.01335 | 0.00865 | 0.00050 | 1.0e-03 | -0.20115 | -0.18176 | -0.18863 | -0.20065 |
| 1e13 | 7 | 1.336e+09 | 1.6e-04 | 0.16456 | 0.06910 | 0.01122 | 0.00059 | 2.0e-03 | -0.29317 | -0.27484 | -0.29239 | -0.29230 |
| 1e13 | 8 | 1.336e+09 | 1.1e-04 | 0.10782 | 0.00976 | 0.00324 | 0.00024 | 1.0e-03 | -0.18547 | -0.16979 | -0.18317 | -0.18512 |
| 1e14 | 3 | 1.241e+09 | 5.7e-05 | 0.07246 | 0.00712 | 0.00293 | 0.00015 | 5.0e-04 | -0.07246 | -0.06534 | -0.06952 | -0.07231 |
| 1e14 | 4 | 1.241e+09 | 5.7e-05 | 0.06768 | 0.00681 | 0.00274 | 0.00013 | 5.0e-04 | -0.06768 | -0.06087 | -0.06495 | -0.06755 |
| 1e14 | 5 | 1.241e+09 | 1.1e-04 | 0.12639 | 0.01167 | 0.00768 | 0.00038 | 1.0e-03 | -0.18931 | -0.17224 | -0.17822 | -0.18891 |
| 1e14 | 7 | 1.241e+09 | 1.7e-04 | 0.15459 | 0.06390 | 0.00963 | 0.00054 | 2.0e-03 | -0.27724 | -0.26097 | -0.27644 | -0.27647 |
| 1e14 | 8 | 1.241e+09 | 1.1e-04 | 0.10173 | 0.00874 | 0.00294 | 0.00024 | 1.0e-03 | -0.17505 | -0.16112 | -0.17290 | -0.17465 |
| 1e15 | 3 | 1.158e+09 | 5.9e-05 | 0.06833 | 0.00635 | 0.00264 | 0.00011 | 5.0e-04 | -0.06833 | -0.06198 | -0.06569 | -0.06821 |
| 1e15 | 4 | 1.158e+09 | 5.9e-05 | 0.06391 | 0.00609 | 0.00245 | 0.00013 | 5.0e-04 | -0.06391 | -0.05781 | -0.06146 | -0.06378 |
| 1e15 | 5 | 1.158e+09 | 1.2e-04 | 0.11902 | 0.01031 | 0.00684 | 0.00035 | 1.0e-03 | -0.17898 | -0.16375 | -0.16900 | -0.17858 |
| 1e15 | 7 | 1.158e+09 | 1.8e-04 | 0.14595 | 0.05954 | 0.00840 | 0.00057 | 2.0e-03 | -0.26322 | -0.24856 | -0.26230 | -0.26243 |
| 1e15 | 8 | 1.158e+09 | 1.2e-04 | 0.09638 | 0.00788 | 0.00263 | 0.00029 | 1.0e-03 | -0.16589 | -0.15337 | -0.16384 | -0.16543 |
| 1e16 | 3 | 1.086e+09 | 6.1e-05 | 0.06474 | 0.00576 | 0.00246 | 0.00016 | 5.0e-04 | -0.06474 | -0.05898 | -0.06229 | -0.06459 |
| 1e16 | 4 | 1.086e+09 | 6.1e-05 | 0.06061 | 0.00553 | 0.00225 | 0.00017 | 5.0e-04 | -0.06061 | -0.05508 | -0.05836 | -0.06044 |
| 1e16 | 5 | 1.086e+09 | 1.2e-04 | 0.11254 | 0.00918 | 0.00615 | 0.00031 | 1.0e-03 | -0.16980 | -0.15614 | -0.16078 | -0.16943 |
| 1e16 | 7 | 1.086e+09 | 1.8e-04 | 0.13829 | 0.05575 | 0.00739 | 0.00052 | 2.0e-03 | -0.25065 | -0.23741 | -0.24970 | -0.24988 |
| 1e16 | 8 | 1.086e+09 | 1.2e-04 | 0.09159 | 0.00716 | 0.00244 | 0.00027 | 1.0e-03 | -0.15767 | -0.14642 | -0.15579 | -0.15725 |
| 1e17 | 3 | 1.022e+09 | 6.3e-05 | 0.06151 | 0.00523 | 0.00226 | 0.00016 | 5.0e-04 | -0.06151 | -0.05629 | -0.05925 | -0.06136 |
| 1e17 | 4 | 1.022e+09 | 6.3e-05 | 0.05761 | 0.00500 | 0.00202 | 0.00015 | 5.0e-04 | -0.05761 | -0.05261 | -0.05559 | -0.05746 |
| 1e17 | 5 | 1.022e+09 | 1.3e-04 | 0.10676 | 0.00820 | 0.00554 | 0.00033 | 1.0e-03 | -0.16160 | -0.14928 | -0.15340 | -0.16126 |
| 1e17 | 7 | 1.022e+09 | 1.9e-04 | 0.13146 | 0.05249 | 0.00663 | 0.00047 | 2.0e-03 | -0.23928 | -0.22732 | -0.23837 | -0.23860 |
| 1e17 | 8 | 1.022e+09 | 1.3e-04 | 0.08728 | 0.00650 | 0.00220 | 0.00023 | 1.0e-03 | -0.15030 | -0.14013 | -0.14858 | -0.14992 |

| window | q (triples) | triples | E_LOS1 | E_SIEVE23 |
|---|---|---|---|---|
| 1e13 | 3 | 1.336e+09 | 0.01216 | 0.00240 |
| 1e13 | 4 | 1.336e+09 | 0.01169 | 0.00190 |
| 1e13 | 5 | 1.336e+09 | 0.03035 | 0.00198 |
| 1e14 | 3 | 1.241e+09 | 0.01084 | 0.00268 |
| 1e14 | 4 | 1.241e+09 | 0.01046 | 0.00204 |
| 1e14 | 5 | 1.241e+09 | 0.02654 | 0.00193 |
| 1e15 | 3 | 1.158e+09 | 0.00974 | 0.00274 |
| 1e15 | 4 | 1.158e+09 | 0.00939 | 0.00213 |
| 1e15 | 5 | 1.158e+09 | 0.02348 | 0.00196 |
| 1e16 | 3 | 1.086e+09 | 0.00887 | 0.00292 |
| 1e16 | 4 | 1.086e+09 | 0.00854 | 0.00221 |
| 1e16 | 5 | 1.086e+09 | 0.02091 | 0.00201 |
| 1e17 | 3 | 1.022e+09 | 0.00808 | 0.00303 |
| 1e17 | 4 | 1.022e+09 | 0.00773 | 0.00228 |
| 1e17 | 5 | 1.022e+09 | 0.01862 | 0.00217 |

cases evaluated: 25 pair cases, 15 triple cases
R1 null rejected (RMS bias > 50 sigma, all): PASS
R2 diag all negative=True, LOS1 sign agreement 340/380: FAIL
R3 data more biased on diagonal than LOS1 in all cases: PASS
R4 HLc within tolerance in 25/25, none beyond 2x: True: PASS
R5 E_HLc < E_LOS1/10 in 25/25: PASS
R6 E_HLc < E_PAIRinf/4 in 25/25: PASS
R7 triples ok in 15/15: PASS
R8 (exploratory) q=7 data more biased than HLc in 5/5: PASS

Ratios in the blind data:
* E_LOS1/E_HLc = 33 to 118.
* E_PAIRinf/E_HLc = 9 to 30.
* E_HLc is 1.6 to 4.5 sigma_cell. That is within the registered tolerances, but above pure noise; section 5 explains the excess.

## 5. Post-hoc check (NOT registered, after the blind data)
The registered HLc (z = 23) leaves a small residual of consistent sign: the data are slightly more biased on the diagonal, by about 1.5e-4 (q = 3) and 3-5e-4 (q = 5). This was predicted in direction by R8. The z-sequence shows HLc still drifting slowly in that direction.

I recomputed the sieve part with z up to 71 on 2e9-long stretches (validated against the exact z = 23 period to 1e-7):
POST-HOC (not registered): HLc with sieve z=71 (2e9-long stretch) vs z=23
L=27.64 q=3 sigma_cell=1.1e-04 | z=23: E=0.00018 diag resid=-0.000175 | z=71: E=0.00008 diag resid=-0.000068
L=27.64 q=4 sigma_cell=1.1e-04 | z=23: E=0.00019 diag resid=-0.000178 | z=71: E=0.00009 diag resid=-0.000073
L=27.64 q=5 sigma_cell=2.1e-04 | z=23: E=0.00039 diag resid=-0.000315 | z=71: E=0.00014 diag resid=+0.000003
L=29.94 q=3 sigma_cell=5.5e-05 | z=23: E=0.00016 diag resid=-0.000163 | z=71: E=0.00005 diag resid=-0.000053
L=29.94 q=4 sigma_cell=5.5e-05 | z=23: E=0.00010 diag resid=-0.000095 | z=71: E=0.00003 diag resid=+0.000011
L=29.94 q=5 sigma_cell=1.1e-04 | z=23: E=0.00050 diag resid=-0.000496 | z=71: E=0.00020 diag resid=-0.000196
L=39.14 q=3 sigma_cell=6.3e-05 | z=23: E=0.00016 diag resid=-0.000155 | z=71: E=0.00003 diag resid=-0.000031
L=39.14 q=4 sigma_cell=6.3e-05 | z=23: E=0.00015 diag resid=-0.000152 | z=71: E=0.00004 diag resid=-0.000041
L=39.14 q=5 sigma_cell=1.3e-04 | z=23: E=0.00033 diag resid=-0.000343 | z=71: E=0.00011 diag resid=-0.000085

With z = 71 the error is at the statistical level (E = 0.5 to 1.8 sigma_cell). So the registered residual is truncation of the model, not a failure of the HL heuristic. This is post-hoc and labelled as such; the registered verdicts above use z = 23 only.

## 6. Caveats
* The tolerances in R4 to R7 were set after looking at the known range (1e8 to 1.01e12). The models were developed on the same range. Only the windows 1e13 to 1e17 are blind.
* Every prediction is the local (window) form at L = log(window midpoint). The paper states its conjecture for cumulative counts against li(x). The two forms differ by O(loglog L/L^2), which is part of the second-order effect tested here. LOS1 is therefore "their constants in local form", not a test of the cumulative statement.
* HLc rests on the HL k-tuple conjecture for all k, as a heuristic, plus the pair-level tail correction for primes > z. The tail correction is checked by its z-stability and by the post-hoc z = 71 run, not proved.
* The triple predictions are uncorrected SIEVE23. Their error (1.9e-3 to 3.0e-3) is about 30 statistical sigma for q = 3, i.e. dominated by the z-truncation. They still beat LOS1 triples by a factor of 2.7 to 15.
* R2 is a FAIL by a narrow margin (89.5% against 90%). It is a rule about LOS1's sign pattern, and it fails because of q = 7.
* The windows are 4e10 long, about 1e9 pairs each. Statistical sigma per cell is 5e-5 to 2e-4. The q = 7 and 8 tables come from the same runs (counts mod 840).
* No claim about the oscillating zero terms Z_{q,v}(H) = O(H^{-3/4}). They are included implicitly in HLc and PAIRinf, since exact singular series are used, but they are not separated out.

## Files
* src/pairs.c: segmented sieve, pair and triple counts mod 840 and 120.
* src/mr.c: Miller-Rabin gate.
* src/model.c and src/model2.c: all-orders HL sieve model, exact period and long stretch.
* src/pairmodel.py: pair-truncated heuristic with exact singular series.
* src/los.py: LOS c1 and c2.
* src/evaluate.py: blind verdicts.
* data/: counts, model outputs, blind_eval.json.
* paper/: arXiv 1603.03720 source.
