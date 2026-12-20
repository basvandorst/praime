# W4b predictions: kappa(n) from zeros + four-point HL + a finite-population term (registered 2026-12-17)

## Status at registration (what was known)

* Known before start: ronde4 kappa(n) for n <= 27 (kappa(26) = 2.637 to three decimals in RESULTS.md section 7,
  kappa(27) = 2.63710 in k27.txt), Q4(n) n <= 27, the four-point bias table n = 16..22, ronde5/k_zeros
  kappa_sr(28) (measured 1.95735, zero-predicted 1.95840) and its exact sumS2(28).
* Computed by me on data so far: only n = 16..25 (train/dec_*.txt, train/ing.txt). Nothing on degree-26, 27 or
  28 prime data: no A_26/A_27/A_28 read, no E_lin, cross or rest at n >= 26, kappa(28) never seen.
* Z(26), Z(27) below were evaluated after the formula was frozen on n <= 25; since kappa(26), kappa(27) were
  known beforehand they are SEMI-BLIND (I saw that Z(27) - 2.63710 = +0.004 when printing). n = 28 is BLIND.

## Definitions

E(g) = A(n,g) - base S(g), base = I^2/2^n, S with mean 4 (S0 = 3.331513539708375), g = 1 .. 2^(n-2)-1,
kappa = sum E^2 / (nadm base), nadm = 2^(n-2) - 1, N = 2^(n-2).

E_lin (Walsh form): W(v) = Walsh transform of the irreducible indicator in u-space (P = t^n+t+1+t(t+1)u). For
each squarefree f (prime factors of degree >= 2), deg f <= T* = floor(n/2) - 1, and a coprime to f, the frequency
v(a,f) has W = M + dW, M = +-I mu(f)/Phi(f). E_lin = inverse transform of 2 M dW on these frequencies. T* is the
largest cutoff with all frequencies distinct (collision needs deg f + deg f' >= n-1; checked: 0 collisions).
E_rest = E - E_lin. In frequency space: cross = (2/N) sum_major 2M dW (dW^2 + M^2 - hatS - E(0)).

Zero formula (exact): sum_g E_lin^2 / (nadm base) = linZ(n,T) =
   4/(N nadm base) sum_{deg f <= T} I^2/Phi(f)^3 sum_{f*|f, f* != 1} |f*| C_{f*}(n),
C_{f*}(n) = sum over primitive chi mod f* of |pi_n(chi)|^2, from the L-function zero tables of W2a
(z12.txt, z13.txt for n = 17..27; n28/z12_28.txt, z13_28.txt for n = 24..28; computed from polynomials of degree
< deg f only). GATE on training: linZ per modulus degree equals the measured value from class counts to <= 1.1e-7
relative at every n = 17..25 and every degree 3..T*.

Diagonal value: Cdiag_{f*}(n) = nprim(f*) ((deg f* - 2) 2^n + 1)/n^2 (random-phase zeros, trivial zero included).
dev(n) = linZ(n,T*) - linZdiag(n,T*): the zero fluctuation of the linear term (training: -13.9 .. +11.3 /n^2, mean
-0.4/n^2; dominated by moduli of degree 4 to 7).

k4(n; ksr) = [2I(I-1) + base^2 Dqn - 2 base sumSE]/(nadm base), sumSE = base sumS2 ksr/2^n, the four-point HL
prediction (ronde4 section 13); Dqn = Q4/2^n - sumS2 (exact table n <= 27; n = 28: -m^2 + Qm + R, Q = -9-4 Sigma,
R = -33.2963, m = n-2, error < 1e-3 in Dqn, < 1e-8 in kappa). sumS2 exact (double S; n = 28 from ronde5 DP).

d3N(n) = 3 base (Q4/2^n)/(N nadm): NEW CONJECTURE C1, the four-point count exceeds base^2 Q4/2^n by exactly the
relative factor 3/N = 12/q^n (finite size of the u-space), i.e. about +200.5/n^2 in kappa. Post hoc in origin
(suggested by ronde4's 12.2/q^n), but no fitted constant.

## Model Z (no fitted parameter)

    Z(n) = k4(n; 2) + d3N(n) + dev(n)

Reasoning: the four-point bias = sum N4 - base^2 Q4/2^n contains the S-weighted sum rule fluctuation
2 base (sumSE - smooth) and the E_lin zero fluctuation; in kappa the sum-rule part cancels exactly against the same
term in k4, so kappa needs only the smooth ksr = 2 plus dev.

Training (n = 17..25), residual (kappa - model) n^2:

| n | 17 | 18 | 19 | 20 | 21 | 22 | 23 | 24 | 25 | rms |
|---|---|---|---|---|---|---|---|---|---|---|
| Z | 2.6 | -0.2 | -4.9 | 1.6 | 11.2 | -6.7 | -1.9 | -0.8 | -1.2 | 4.81 |
| B4 = k4(2) (four-point) | 201.4 | 206.1 | 181.6 | 207.3 | 223.0 | 199.1 | 190.6 | 186.5 | 202.2 | 200.1 |
| B4 + d3N (no zeros) | 1.2 | 6.6 | -18.8 | 7.3 | 22.5 | -1.2 | -9.9 | -13.9 | 1.7 | 11.79 |

## Tolerance

The only unmodelled error is the fluctuation of E_rest^2 (no theory): training rms 4.81/n^2. Known terms are
negligible: ksr mean 2 vs 2.004 (0.13/n^2), Dqn extrapolation (1e-8), Moebius 2^(-n/2) corrections in Cdiag
(< 1e-4 relative of linZ). tol = 3 x 4.81/n^2 = 14.4/n^2.

## Predictions

| n | status | Z | tol | window | B4 (4pt) | B4+d3N | B3 = B4 + 198.8/n^2 (smooth fit of training bias) | dev n^2 | linZ(T*) |
|---|---|---|---|---|---|---|---|---|---|
| 28 | BLIND | 2.70307 | 0.0184 | [2.6847, 2.7215] | 2.45052 | 2.70623 | 2.70409 | -2.5 | 1.32948 (T*=13) |
| 27 | semi-blind | 2.63346 | 0.0198 | [2.6137, 2.6532] | 2.38735 | 2.66238 | 2.66005 | -21.1 | 1.16416 (T*=12) |
| 26 | semi-blind | 2.63864 | 0.0213 | [2.6173, 2.6599] | 2.32093 | 2.61746 | 2.61501 | +14.3 | 1.30780 (T*=12) |

## Verdict rules

* P1 (main, n = 28): kappa(28) in [2.6847, 2.7215]. PASS/FAIL.
* P2 (n = 28): |kappa - Z| < |kappa - B4|. Expected pass (B4 misses by ~0.25).
  Z vs B4+d3N and vs B3 at n = 28: NOT expected to discriminate (dev(28) = -2.5/n^2 < noise 4.8/n^2); reported
  without a verdict weight.
* P3 (semi-blind n = 26, 27): kappa in window AND |kappa - Z| < |kappa - (B4+d3N)| at both (dev is large there:
  +14.3 and -21.1 /n^2). PASS = all four.
* D1 (blind decomposition, n = 26, 27, 28): measured sum E_lin^2/(nadm base) at T* = linZ above to 1e-6 relative.
* D2: |cross(T*)| <= 0.06 at each of n = 26, 27, 28 (training max 0.040, rms 0.021).
* D3: cross(T*) = cubic part (2M dW^3 term) to within 0.002 at each n (training: max difference 0.0006 for
  deg <= T*).
* Fraction of the four-point bias explained at n = 28: (Z - B4)/(kappa - B4), reported (no verdict).
* Gate before verdicts: I(28) = Moebius count, sum A = I(I-1), kappa(26), kappa(27) reproduce ronde4 (2.637,
  2.63710).
