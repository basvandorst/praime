# Saturation model per conductor type vs the parity split of the near field (fork z_sat2, 24 Dec 2026, 20:03-20:35 UTC)

Question: does the Heisenberg-deficit (saturation) model of 9ii, applied separately to the two conductor types of each modulus
(class k = 1 mod 4: chi_{k} even + chi_{-4k} odd; class k = 3 mod 4: chi_{-k} odd + chi_{4k} even; S_k = (A_1 + A_2)/2 on p = 1 mod 4),
produce the registered parity split of 9ww (V_1 - V_3 = +0.31, -0.24, +0.44, -0.05, +0.17 on the five bands at [450000, 600000))?

## 1. Semiclassical saturation model, sharp cell [450000, 600000) (model; `sat2.py`, `sat2.log`, `sat2.json`)
D(q, a) = E[A^2] - pi_all with the exact mean density rho(gamma; q, a) and the sine-kernel saturation (9ii, DERIVATION.md Sec. 3);
V_class = [D(k, a_1) + D(4k, a_2)] / (2 pi_all), independent L-functions. Result on the 1/6-octave grid 0.3-8.5:
V_1 - V_3 = 0.00000 for r < 0.7 (to 5 decimals), -0.00005 at r = 1, -0.0006 at r = 2, -0.0025 at r = 4.5, -0.0031 at r = 7-8.
Reason (exact in the model): D(q, 0) - D(q, 1) = -128.8 at every q below 4e6, i.e. the parity shift of the deficit is
q-independent (it is int cos(gamma y) [Re psi(1/4 + i gamma/2) - Re psi(3/4 + i gamma/2)] over the saturated heights, which does
not depend on q while gamma_c = 2 pi sqrt(xx')/q is above ~3), so it cancels between the conductors k and 4k of a modulus.
The saturation model is **parity-blind** at r < 2 and gives a smooth, monotone, negative drift of -0.003 beyond. Measured at the
peak: +0.44 (18 s.e.); model: -0.00005. Sign pattern + - + - +: not produced.

## 2. Full determinantal USp model with the two densities (model; `usp_par.py`, `usp_par.log`, `usp_par.json`)
Gaussian window in log p, sigma = 0.1, at x_c = 519615 (va_usp.py structure, P_1 = 3515): variance-only difference between
+0.0017 (r = 1) and -0.0052 (r = 5), smooth; with the mean term (E A_1 + E A_2 + 2 c_sq)^2 the difference is +0.008 at r = 0.45,
-0.020 at r = 1.6-2, -0.002 at r = 8: one broad smooth bump, wrong sign at the peak and in the dip, 20-100 times too small.
The one-level (diagonal) difference is 0 to 5 decimals at every r.

## 3. Diagnosis (computed)
Neither the saturation model nor the full USp model with exact even/odd densities produces a sign-alternating V_1 - V_3;
both are smooth and 100x too small. **The parity split is not a one-level / saturation effect**; as in 9mm/9bk for the pooled dip,
it is two-point and arithmetic. No prediction registered (clause of the brief: register only if the model gets the sign pattern).

## 4. Where the split sits: exact decomposition of V_1 - V_3 by L-function (computed; two independent routes)
Identity: S_k^2 - P_1 = (1/4)[(A_1^2 - pi) + (A_2^2 - pi) + 2 (A_1 A_2 - (P_1 - P_3))], A_1 over all cell primes with conductor k,
A_2 with conductor 4k, pi = P_1 + P_3 coprime primes. So V = own_k + own_4k + cross_L exactly.

### 4a. Prime side, sharp cell [450000, 600000), all 11431 primes, every odd squarefree k in the bands (`colsums_all.py`, `analyze_all.py/.log/.json`; 16-group prime bootstrap with resample baselines)
| band | V_1 - V_3 (9ww check) | own conductor k | own conductor 4k | cross-L |
|---|---|---|---|---|
| [0.31,0.36) | +0.3145 (0.035) | +0.137 (0.025) | +0.190 (0.024) | -0.013 (0.034) |
| [0.60,0.72) | -0.2359 (0.034) | -0.031 (0.015) | -0.050 (0.013) | **-0.155 (0.025)** |
| [0.90,1.10) | +0.4397 (0.026) | +0.123 (0.013) | +0.130 (0.012) | **+0.187 (0.016)** |
| [1.20,2.00) | -0.0486 (0.007) | -0.008 (0.005) | -0.004 (0.005) | **-0.036 (0.006)** |
| [4.00,5.50) | +0.1659 (0.008) | +0.061 (0.004) | +0.022 (0.004) | **+0.084 (0.005)** |
(the V_1 - V_3 column reproduces analysis.json of 9ww to 4 digits.) The cross-L term (covariance of the prime sums of
L(s, chi_{k*}) and L(s, chi_{-4k*}), i.e. pairs p, p' weighted by chi_{-4}(p')) carries 42 % of the peak, 66 % of the 0.6-0.72
band, 74 % of the dip and 50 % of the 4-5.5 excess; only the innermost band [0.31, 0.36) is pure own-variance.
Per class at the peak: own_k = +0.134 (class 1, even chi_k) vs +0.011 (class 3, odd chi_{-k}); own_4k = +0.062 (class 1, odd
chi_{-4k}) vs -0.068 (class 3, even chi_{4k}). So the peak is **not** a property of even characters: at conductor 4k the odd
character is the one with the excess. Both L-functions of a class-1 modulus (real field Q(sqrt k) and imaginary field Q(sqrt -k)
with discriminant -4k) carry a positive peak, both of a class-3 modulus (disc -k and 4k) do not. The label is k mod 4 of the
modulus, i.e. the sign of k* (which of the two fields has the odd discriminant), not the parity of the character. This refines
the 9ww reading "peak and 4-5.5 excess are even-character effects".

### 4b. Zero side, Gaussian window sigma = 0.1 at x_c = 519615, pari zeros to height 40 of both L-functions, 120 moduli per class at [0.9, 1.1), 60 per class at [1.2, 2.0) (`zeros_par.py/.log/.json`, `analyze_zeros.py/.log`; bootstrap over moduli)
Explicit formula exact per modulus: rms(S - S_zeros) = 0.38-0.55 against rms S = 55-64 (zeros above 40 + Gamma term), rms(A_1 - zeros) 0.10-0.13.
(S^2 - P)/P = one-level [(1/4) sum_gamma h^2, diagonal in zeros] + own two-point per L + cross-L [(1/2) Z_1 Z_2] + const + ... :

| peak [0.9,1.1) | V | one-level | own 2-pt k | own 2-pt 4k | cross-L | const (prime powers x mean) | mean^2 |
|---|---|---|---|---|---|---|---|
| class 1 | +0.183 (0.146) | +0.996 (0.009) | +0.069 (0.079) | -0.021 (0.062) | +0.221 (0.095) | -1.082 (0.021) | +0.104 (0.066) |
| class 3 | -0.127 (0.108) | +1.002 (0.008) | +0.050 (0.060) | -0.075 (0.055) | -0.129 (0.086) | -0.977 (0.018) | +0.027 (0.029) |
| diff 1-3 | +0.310 (0.182) | **-0.006 (0.012)** | +0.019 (0.103) | +0.054 (0.083) | **+0.350 (0.124)** | -0.105 (0.027) | +0.077 (0.072) |

The one-level density of the actual zeros is parity-blind to 0.012 (the split is 0.31-0.44): **none of V_1 - V_3 is one-level**.
It is two-point: the cross-L covariance of the zeros of L(s, chi_{k*}) and L(s, chi_{-4k*}) (+0.35 +- 0.12 here; +0.19 +- 0.02
of 0.44 on the sharp cell with full statistics) plus the own connected pair correlations (+0.25 of 0.44 on the sharp cell; here
+0.07 +- 0.13). The two routes agree within their errors. Dip band (60 per class): diff +0.11 +- 0.20, one-level -0.011 +- 0.017:
same statement, no resolution of the sign at this sample size. The zero counts (89 and 98 to height 40) and first zeros
(0.46/0.34 vs 0.40/0.38) differ between the classes only through the parity of each L (lowest zero of odd L lower), as the
mean densities say; this one-level difference does not reach V.

## 5. Verdict (labels)
- model: saturation and USp with exact even/odd densities: V_1 - V_3 smooth, |.| < 0.005 (variance) / 0.02 (with mean term), no alternation: FAIL to explain 9ww.
- computed (exact identity + data): the split resolves into own_k + own_4k + cross_L; cross_L is 42-74 % in every band from 0.6 p
  outward; at the peak both L-functions of a class-1 modulus carry the excess, so the label is k mod 4 (sign of k*), not character parity.
- computed (zeros): one-level part of the split = -0.006 +- 0.012 at the peak; the split is entirely connected two-point, dominated
  by the cross-L correlation between the zeros of the two quadratic L-functions chi_{k*}, chi_{-4k*} at tau ~ 1.
- Next object: the cross two-point function of the pair (L(s, chi_D), L(s, chi_{-4D})) at form-factor time 1 with its arithmetic
  factor (the twist chi_{-4} restricts the Hardy-Littlewood off-diagonal to pairs p' = 3 mod 4 with a minus sign), as a function of
  sign(D): this is the 9ww twisted sum T(N; M) read in the zeros.
Files kept: scripts, logs, sat2.json, usp_par.json, analyze_all.json, zeros_par.json (190 kB); colsums_all.npz deleted.
