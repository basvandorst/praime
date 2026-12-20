# Round 4: results (2026-12-15)

Predictions were fixed in PREREG.md before any code ran (C was registered after B, before any spectrum
was computed). Verdicts are against those rules as written.

| # | experiment | verdict | key number |
|---|---|---|---|
| B0 | validation against round 1 | PASS | I(n) and A(n, t^2+t) reproduce e1.txt exactly for n = 16..29; all inadmissible shifts give exactly 0 |
| B1 | square-root cancellation of the HL error over F2 | PASS | theta = 0.5139 (rule 0.5 +- 0.05) over n = 20..32, c = 1.28; max abs Z = 7.50 (rule <= 20) |
| B2 | dispersion sqrt(2) from the ordered-pair doubling | **FAIL** | sd(z) = 0.713 (n=16) rising to 0.866 (n=32), never near 1.414; the doubling argument is wrong |
| B3 | all shift dependence sits in S(h) | PASS | at n = 28 and 30 the six correlations are +0.018, +0.004, -0.009, -0.074, +0.015, +0.008 |
| B4 | no secondary term | PASS | mean_h z within +-2 sd/sqrt(1023) for 15 of 17 degrees |
| B5 | Gaussian shape of the residual over shifts | FAIL (3 of 4) | n=28: skew -0.000, kurt -0.161; n=30: skew 0.174 but kurt 0.579 (rule <= 0.5) |
| C1 | Parseval | PASS | relative error 0 at n = 14..24 (a check on the transform) |
| C2 | Gaussian fourth moment of the spectrum | **FAIL** | kappa = 3.83, 12.1, 31.1, 89.8, 276.1 at n = 14, 18, 20, 22, 24: it grows without limit |
| C3 | spectral identity reproduces B's variance | FAIL | below-threshold part gives 4.01 (n=20) and 4.09 (n=24) times base, B measures 2.3-3.0 |
| C4 | Bragg peaks are the sieve, amplitude 1/(abs P - 1) | PART | amplitude law holds to 0.4%; the registered set equality fails (see below) |
| C5 | fresh-data test over F3 | **FAIL** | kappa_F3 = 0.32, 0.31, 0.57, 0.54, 0.63, 0.24, 0.80 at n = 12..18, against the registered 3; sub-Poisson, noisy, n = 17 an outlier |
| D | exact sum rule for the total error (not registered) | law | total error = q/(q-1) times base, verified at q = 2, 3, 5, 7, 11 |
| C6a | the fold reproduces B exactly | PASS | all 1023 counts at n = 24 reconstructed exactly from the spectrum |
| C6b | the mean structure is the peaks | PASS | sd over shifts: (S-1)base 23834.8, peak classes 23891.9, ratio 1.0024 |
| C6c | H1 sieve tail vs H2 background | H2 | removing the background drops Var(E) from 2.748 to 1.253 (-54%); removing the quartic+ peaks raises it to 387 (they carry S); corr(background, E) = +0.76, corr(peaks, E) = +0.01 |

Score: 7 pass, 5 fail, 1 part, 1 decided (C6c). Four of the fails are my own prediction errors
(B2 algebra, C2/C3 a wrong model, C5 a constant carried over from the wrong model); B5 misses by
0.079 on one of four clauses. My side bet on C6c (H1) was also wrong.

## 1. The error term of Hardy-Littlewood over F2 (new)

Round 1 tested only the main term of the twin-irreducible count (right to 0.03% at degree 26-29).
Over fixed q = 2 the asymptotic itself is open (Sawin-Shusterman need q large), so the error term is
the unmeasured object. Grid: n = 16..32, all 1023 admissible shifts of degree <= 11.

**Admissibility is forced, not chosen.** An irreducible f of degree >= 2 over F2 has f(0) = f(1) = 1,
so f and f+h both irreducible requires h(0) = h(1) = 0, i.e. t(t+1) | h. Every other shift gives
exactly zero twins (checked). Round 1's "7 shifts" were exactly the multiples of t^2+t of degree <= 4.

**Result.** With M(n,h) = S(h) I(n)^2 / 2^n and w = (A - M)/sqrt(I(n)^2/2^n):

| n | Var(w) | n | Var(w) | n | Var(w) |
|---|---|---|---|---|---|
| 16 | 1.964 | 22 | 2.566 | 28 | 2.799 |
| 18 | 2.170 | 24 | 2.748 | 30 | 2.977 |
| 20 | 2.427 | 26 | 2.538 | 32 | 3.034 |

so the error is 2^(n/2)/n in size with a constant near sqrt(3), i.e.

    A(n,h) = S(h) I(n)^2/2^n + E,   mean_h E = 0,   Var_h E = kappa I(n)^2/2^n,  kappa = 2.0 -> 3.0.

Square-root cancellation holds (theta = 0.514), the shift dependence is carried entirely by the singular
series (all six correlations below 0.08: the local structure fixes the mean and leaves no trace in the
fluctuation), and there is no secondary term. The dispersion is **sub-Poisson**: Var(E)/M = kappa/S(h)
= 0.5 to 0.78 over this range, in line with rounds 1 and 2 finding sub-Poisson behaviour in every
prime statistic they touched, and against the registered sqrt(2).

A scan over the degree of the shift at n = 24, 28, 30, 32 (400 random admissible shifts per degree) shows the law is
not an artefact of the low-degree shifts B used, and that kappa does not keep climbing:

| deg h | n = 24 | n = 28 | n = 30 | n = 32 |
|---|---|---|---|---|
| 12 | 2.98 | 2.67 | 2.71 | 2.75 |
| 20 | 2.36 | 2.88 | 2.44 | 2.75 |
| 23 / 27 | 2.28 | 2.38 | 2.60 | |
| B's deg <= 11 set | 2.75 | 2.80 | 2.98 | 3.03 |

so kappa = 2.7 +- 0.3, flat in n for n >= 24. The upward drift that B's grid showed from 1.96 at n = 16
belongs to the low-degree subspace, not to the law.

## 2. The spectrum behind it (new, and it kills the explanation)

Exactly: A(n,h) - I(n)^2/2^n = sum_f u(f)u(f+h) = (1/2^n) sum_a uhat(a)^2 (-1)^(a.h), so every twin count
in B is a Fourier coefficient of the squared Walsh spectrum of the irreducibility indicator. Parseval
fixes its second moment exactly: mean_a uhat^2 = I(n) - I(n)^2/2^n.

That suggested the explanation registered as C: a Gaussian spectrum would give mean uhat^4 = 3 (mean uhat^2)^2
and therefore Var(E) = 3 I^2/2^n exactly, matching the measured 2.8-3.0 at n = 28..32. **It is false.**
The fourth moment of the spectrum does not converge: kappa = 3.8, 12.1, 31.1, 89.8, 276.1 at
n = 14, 18, 20, 22, 24. The spectrum is heavy-tailed at every scale.

What it is instead, and this part is clean:

- **The peaks are the sieve, with an exact Ramanujan amplitude law.** |uhat(a)|/I(n) = 1/(|P| - 1) for the
  frequency dual to the prime P, multiplicatively over the primes entering a. Measured at n = 24:
  1.000000 for the two norm-2 primes (1/1), 0.333352 and 0.333324 for t^2+t+1 (1/3), 0.143394 and
  0.142879 for the two cubics (1/7 = 0.142857). The largest coefficient outside the degree <= 3 group is
  0.067151 = 1/14.89, i.e. the 1/15 of the quartics. This is the function-field twin of the diffraction
  law in "De fysica van priemen" (S(2 pi a/q) = N (c_q(a)/phi(q))^2): same Ramanujan sums, exact here.
- **There is no Bragg/diffuse dichotomy.** The peaks continue at every amplitude: 1, 1/3, 1/7, 1/15,
  1/21, 1/31, ..., so any threshold cuts through the hierarchy rather than between two components.
  At n = 24 the rule "|uhat| > 10 sqrt(I)" selects 4191 frequencies of which only 435 lie in the degree <= 3
  group, and 588 group members fall below it (1/147 is smaller than the threshold while 1/15 is larger).
  That is why C4's set equality fails while its amplitude law holds, and it is the function-field version
  of "effectively limit-periodic" (Torquato, Zhang, de Courcy-Ireland) for the integer primes.
- So kappa ~ 3 for the twin counts is **not** explained. It is a fourth moment smoothed over the
  low-degree shift subspace, not the raw fourth moment of the spectrum, and that smoothing is what
  remains to be computed.

## 3. Honest notes

- B2 and C2/C3 are prediction errors of mine, not measurement failures. B2's doubling argument ignores
  that the variance is over shifts, not over a random set. C2/C3 assumed a two-component spectrum; the
  spectrum has no such split, and with primes of degree <= 4 the "Bragg group" already spans the whole
  frequency space (dimension 1+1+2+6+12 >= n), so the registered split degenerates to "everything".
- The degree-3 peak amplitudes at n = 14 (0.1628, 0.1404 against 1/7) are off by the size of the
  background, sqrt(I)/I; by n = 24 they agree to 0.4%. Finite-size corrections to a Bragg amplitude are
  exactly one background unit.

## Files
PREREG.md, f2twin.c (bitset sieve + XOR-popcount twin counter), fwht.c (Walsh transform, peak
classification, moments), analyse_b.py, analyse_b2.py, fit_b.py, degscan.py, b_raw.txt (17 x 1023
counts), degscan24.txt, degscan_hi.txt.
Rebuild: gcc -O3 -march=native -o f2twin f2twin.c ; gcc -O3 -march=native -o fwht fwht.c -lm.

## 4. Where the error term lives (C6, and it answers section 2's open question)

B's 1023 shifts are exactly the nonzero elements of the 10-dimensional subspace V = span{t(t+1)t^j}.
So the whole of experiment B is one Walsh transform of size 1024 of the spectrum folded over the cosets
of V-perp, and the fold splits additively by frequency class. Verified: the reconstruction gives all
1023 counts at n = 24 exactly.

| class | frequencies (of 2^24) | what it does |
|---|---|---|
| A: duals of primes of degree <= 3 | 1,023 | carries the singular series |
| B: other peaks, abs uhat > 3 sqrt(I) (quartics and up) | 63,852 | carries the rest of the singular series |
| C: the background | 16,712,340 | carries the error term |

Classes A and B together reproduce S(h) to 0.24% in standard deviation across the shifts. Removing class C
from the fold drops Var(E)/base from 2.748 to 1.253, and the background correlates with the error term at
+0.76 against +0.01 for the peaks. So the registered decision goes to **H2: the error is the background**,
and my side bet on the sieve tail (H1) was wrong.

That also resolves why kappa ~ 3 survives even though the raw spectrum has a divergent fourth moment
(section 2): the fold averages 2^(n-10) frequencies per label, so the folded background is Gaussian by the
central limit theorem while the raw spectrum stays heavy-tailed. The twin counts never see the raw
spectrum, only the fold.

## 5. The same law over F3 (C5): the registered constant fails, the ratio speaks

Over F3 every shift is admissible, and the counts come in equal pairs A(n,h) = A(n,2h). Measured
kappa_F3 = 0.32, 0.31, 0.57, 0.54, 0.63 at n = 12..16 (728 shifts of degree <= 5 each), against the
registered 3: a clear FAIL, and sub-Poisson against the iid-model value 1.

What the two fields say together, at matched population size (F3 at n = 16 is 43M polynomials, F2 at
n = 25.4):

| field | iid-model kappa | measured kappa |
|---|---|---|
| F2 | 2 (the map f -> f+h is an involution, so twins come in counted-twice pairs) | 2.7 +- 0.3, flat for n >= 24 |
| F3 | 1 (orbits of size 3, no doubling) | 0.63 at n = 16, still rising |

The measured ratio 2.7/0.63 = 4.3 is the square of the characteristic-2 doubling, not the factor 2 the iid
model gives, so the mechanism registered in B2 is real at the level of the ratio while its absolute
baseline was wrong. Whether kappa_F3 converges to 0.67 (= kappa_F2/4) is open; degree 17 is running.

## 6. An exact sum rule for the error term (experiment D, new; not pre-registered)

Not a prediction test: an identity, found by combining two things that were already on the table.

Exactly, with no error term: every ordered pair of distinct irreducibles of degree n has a difference h
of degree < n, so sum over all h of A(n,h) = I(n)(I(n) - 1). The singular series average can be computed
independently of any prime data (one multiplicative sieve over the shifts). Subtracting the two gives the
total Hardy-Littlewood error over all shifts at once.

Measured, over F2 (deficit = q^n/I(n) + total error / base):

| n | 16 | 20 | 22 | 24 | 26 |
|---|---|---|---|---|---|
| total error / base | 1.9373 | 1.9802 | 1.9893 | 1.9938 | 1.9970 |

so the total error is 2 I(n)^2/2^n, approached with a q^(-n/2) correction. The pattern over other fields,
with q = 5, 7, 11 computed after the law was read off q = 2 and 3:

| q | total error / base | deficit minus n | q/(q-1) |
|---|---|---|---|
| 2 | 1.9970 (n=26) | 2.0001 | 2 |
| 3 | 1.4577 (n=10), 1.5545 (n=14) | 1.5000 | 1.5 |
| 5 | 1.2468 (n=10) | 1.2500 | 1.25 |
| 7 | 1.1633 (n=8) | 1.1667 | 7/6 |
| 11 | 1.1000 (n=7) | 1.1000 | 11/10 |

**sum over deg h < n of S(h) = q^n - q^n/I(n) - q/(q-1) + O(q^(n/2)),  q^n/I(n) = n + O(n q^(-n/2))**

**sum over deg h < n of [A(n,h) - S(h) I(n)^2/q^n] = (q/(q-1)) I(n)^2/q^n + O(q^(n/2))**

Both halves of the deficit have a meaning. Writing prod over P | h of (|P|-1)/(|P|-2) as a divisor sum
over squarefree d and counting multiples gives sum_h S(h) = q^n times prod_P (1 - 2/|P|)(1 - 1/|P|)^-2
(1 + 1/(|P|(|P|-2))), and that product is identically 1, term by term. So the full sum is exactly q^n and
the whole deficit is two truncations: excluding h = 0 costs about n, and cutting the divisor sum at
degree < n costs exactly q/(q-1). The result is therefore essentially a theorem, not a conjecture, and
being a short derivation it may well be known or folklore; the verification over five fields is ours.

What it says about primes: individual errors are of size sqrt(3 base) and there are q^n of them, so a
random walk would give about sqrt(3 q^n base) = 10^4 base at n = 26. The actual total is 2 base. The error
term cancels to a constant across the shift family, which is a hard constraint on its shape and explains
B4: the per-shift mean error is 2 base/2^(n-2), i.e. 0.0004 to 0.009 standard deviations, invisible.

This is the function-field counterpart of Montgomery-Soundararajan's
sum_{h<=H} S(h) = H - (1/2) log H - (1/2)(gamma + log 2 pi) + O(H^(-1/2+eps)). The shape matches (H minus
a logarithm minus a constant); the coefficient does not: in the function field the deficit is exactly one
degree, i.e. log H / log q, not (1/2) log H, and the constant is q/(q-1) rather than 1.1527. The
q-dependence of the coefficient is real, not a units artefact: it is 1/log q per unit of log H, so the
two worlds agree only at q = e^2.

Engines: ssum.c (F2), ssum3.c (F3), ssumq.c (any prime q).

## 7. The variance constant: the count is asymptotically Poisson about Hardy-Littlewood (experiment E, new)

Two Walsh transforms give every twin count at once: FWHT the irreducibility indicator, square it, FWHT
back. So kappa is measurable exactly over the whole shift family instead of being estimated from a sample.
Validation: sum_h A = I(I-1) to the last digit, and the sum rule of section 6 comes out at 1.99384 (n = 24)
and 1.99699 (n = 26), matching ssum.c, which never touches prime data. Two independent engines.

| n | 16 | 17 | 18 | 19 | 20 | 21 | 22 | 23 | 24 | 25 | 26 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| kappa | 1.927 | 2.003 | 2.138 | 2.126 | 2.286 | 2.380 | 2.398 | 2.438 | 2.492 | 2.569 | 2.637 |
| lambda = kappa/4 | .482 | .501 | .535 | .531 | .571 | .595 | .600 | .609 | .623 | .642 | .659 |
| n (1 - lambda) | 8.3 | 8.5 | 8.4 | 8.9 | 8.6 | 8.5 | 8.8 | 9.0 | 9.0 | 9.0 | 8.9 |

kappa does not settle; lambda = Var(E)/M does, on a straight line in 1/n. The mean of S over the
admissible shifts is exactly 4 (the sum rule: sum_h S = 2^n over 2^(n-2) shifts), so

    Var(E) = S(h) I(n)^2/q^n (1 - c/n),   c about 8.8,

that is: **the twin count is asymptotically Poisson about its own Hardy-Littlewood mean**, approached from
below with a 1/n (i.e. 1/log x) sub-Poisson deficit. The earlier figure kappa = 2.7 +- 0.3 was this law
seen through one window: at n = 28..32 it gives 2.64, 2.70, 2.76 against the sampled 2.67, 2.71, 2.75.

Per singular-series class the same law holds with its own constant (n = 22 against n = 26):

| class | S | Var/base at n=22 | at n=26 | lambda at 26 | n(1-lambda) |
|---|---|---|---|---|---|
| no small factor | 3.3315 | 2.1129 | 2.3033 | 0.6917 | 8.0 |
| divisible by t^2+t+1 | 4.9973 | 2.9066 | 3.2578 | 0.6516 | 9.1 |
| divisible by a cubic | 3.8868 | 2.2902 | 2.5515 | 0.6559 | 8.9 |
| divisible by a quartic | 3.5695 | 2.1949 | 2.4017 | 0.6727 | 8.5 |

At finite n the variance's local factor is below the mean's (1.414 against 1.500 for t^2+t+1 at n = 26,
1.108 against 1.167 for a cubic), and it rises with n (1.376 at n = 22, 1.414 at n = 26), so the shortfall
is finite-size and not a second local law. Each class converges to Poisson at its own rate, c = 8.0 to 9.1.

So the structure is now complete at two levels: the sieve fixes the mean (S(h), to 0.24%) and fixes the
variance too (S(h) again, Poisson), and what the sieve does not touch is only the sign of each individual
error. The shape of the sub-Poisson constant c, and whether it is the same over other fields, is open:
over F3 the sampled lambda is 0.63 (n = 16) and 0.80 (n = 18), rising the same way, with mean S = 1 there.

Engine: kappa.c (two FWHTs + the multiplicative sieve for S, per-class breakdown).

## 8. Determining c (experiment E2, exploratory, not pre-registered)

Target: c in Var(E|h) = S(h) I^2/q^n (1 - c/n). Everything below is exact arithmetic, no sampling, but it
was computed after seeing section 7, so the limit claim is a hypothesis to register, not a tested one.

**c is not determined by the measurement, and precision is not the obstacle.** All twelve kappa values are
exact. Fitting kappa = K - c/n + d/n^2 with the limit K forced gives an rms residual of 0.0293, 0.0288,
0.0284, 0.0284, 0.0290 for K = 3.60, 3.70, 3.83, 4.00, 4.18: flat. The data cannot see the limit. The
residuals (+-0.06, largest at n = 19 and 21) are not noise, since every value is exact: they are real
arithmetic structure with no model yet. Free fits give K = 3.72 (two parameters), 3.92 (three), 3.67 +- 0.33
(Richardson on consecutive pairs). With K = 4 forced, c = 8.67, but the per-degree estimate n(4-kappa)/4
drifts monotonically 8.29 -> 9.20, so K = 4 is compatible, not confirmed.

What is much better behaved is the **generic class**: shifts with no prime factor of small degree
(S = 3.3315). There n(1 - lambda) = 7.58, 8.06, 8.05, 8.25, 8.02 at n = 18, 20, 22, 24, 26, so
c0 = 8.1 +- 0.2, against 8.8 for the average over all shifts. c is therefore not one number but a local
function: each small prime factor of h adds its own piece (9.2 for t^2+t+1, 9.0 for a cubic, 8.5 for a
quartic). Both 8 and 12 log 2 = 8.3178 are compatible with c0.

Three things were ruled out along the way.

**The drift is not a normalisation artifact.** Redone with von Mangoldt weights, where every normalisation
is exact (sum_f Lambda = 2^n to the digit, so base = 2^n with no correction, and sum_h A = 2^(2n) - sum
Lambda^2 reproduces the engine's value exactly), kappa comes out 1.88523, 2.12321, 2.28284, 2.39666 at
n = 16, 18, 20, 22 against 1.92696, 2.13803, 2.28575, 2.39807 for the indicator: identical from n = 20 on.
The rise survives the weight change and the inclusion of prime powers. (In the Lambda version the
inadmissible shifts no longer vanish, because powers of t and t+1 are in the support, which flips the
sum rule to -2 over the admissible shifts and +2.03 over all of them.)

**No local random model gives lambda -> 1.** For an iid Bernoulli set with the same local densities the
variance is exactly 2M, lambda = 2, with no 1/n term. Taking the set of exactly I elements instead
(hypergeometric) gives lambda = 2 - 10/n: a 1/n deficit of the right shape, but off the wrong baseline and
far above the data (5.04 against 2.64 at n = 27). The halving from 2M to M is arithmetic.

**The sum rule does not extend to higher powers.** sum_h S^j E = 2 base <S^(j+1)> holds exactly at j = 0
(section 6, a theorem) and numerically near 2 at j = 1 (1.988, 1.977, 1.993, 2.044, 2.054 at n = 14..22,
drifting), but at j = 2 the figure is 1.71, 1.91, 2.24, 1.75, 2.62 and at j = 3 it scatters from 0.89 to
3.81: dominated by the rare high-S shifts. There is no family.

### What c is, exactly

With the measured identity sum_h S A = base sum_h S^2 (1 + 2/2^n) and the degenerate-quadruple count
2 I(I-1), the whole of kappa is a truncation effect:

    kappa = 8 + 4 base [ (1/2^n) sum_(h,k) S4(h,k) - sum_h S^2 ],

where S4 is the four-point singular series of {0, h, k, h+k} and the bracket is a difference of two
truncated divisor sums whose main terms cancel; what is left is of relative size n^2/2^n = 1/base, which is
why multiplying by base leaves an O(1) number. This is the same mechanism as section 6, where the entire
answer q/(q-1) came from cutting the divisor sum at degree < n.

One of the two sums is now closed form. By the same divisor-sum derivation,

    sum_h S(h)^2 = S0^2 [ 2^(n-2) B(n) - T(n) ],
    B(n) = sum over squarefree d of degree <= n-2 of prod_(P|d) e_P/|P|,
    T(n) = the same sum with e_P,            e_P = (2|P| - 3)/(|P| - 2)^2,

both computable exactly by a DP over prime degrees. Against the sieve: ratio 1.00000000 at n = 14, 16, 18,
20, 22 (to nine digits). T(n) = 13.76, 17.18, 20.95, 25.09, 29.58 is the truncation term, growing like n^2
up to the Mertens logarithms, and it is this term that carries the O(1) and 1/n content.

The remaining piece is the four-point sum. Its local factors are forced (char 2): |P|^3/(|P|-1)^3 when P
divides both h and k, |P|^3(|P|-2)/(|P|-1)^4 when it divides exactly one of h, k, h+k, and
|P|^3(|P|-4)/(|P|-1)^4 when it divides none, which vanishes at |P| = 4 and so forces t^2+t+1 to divide one
of h, k, h+k. So the sum is a DP over three states per prime with a coupled degree constraint on the pair:
a well-defined computation rather than a mystery, but a real piece of work.

Worth saying plainly: that computation assumes Hardy-Littlewood for quadruples, which at fixed q is open.
So the exact-c programme is not a derivation of kappa from nothing. It turns the measured sequence
kappa(16..27) into a **test of the four-tuple conjecture at fixed q**, with the two-tuple conjecture
already tested in sections 1-6. That is the right next experiment, and it should be registered first.

Engines: kappa.c (exact kappa, full shift family), kappa3.c (O(1) class lookup), kappa5.c (sum-rule powers),
kappaL.c (von Mangoldt weights).

## 9. Experiment F, setup and the part that is already proved (2026-12-16)

Registered in PREREG.md before any computation. Three independent computations of the four-point sum Q4(n)
are running; what follows was derived and checked before any of their numbers came in.

### The main terms cancel identically, prime by prime

For a random pair (h,k), prime P is in state "divides both" with probability u^2, "divides exactly one of
h, k, h+k" with probability 3u(1-u) and "divides none" with probability 1-3u+2u^2, where u = 1/|P|. With the
three local factors of S4 this gives

    E[S4 local] = [u^2(1-u) + 3u(1-u)(1-2u) + (1-3u+2u^2)(1-4u)]/(1-u)^4 = (1 - 4u + 6u^2 - 3u^3)/(1-u)^4.

For S(h)^2 over a random shift, with probability u that P | h,

    E[S^2 local] = [(1-u)(1-2u)^2 + u(1-u)^2]/(1-u)^4 = (1 - 4u + 6u^2 - 3u^3)/(1-u)^4.

The same polynomial. Checked numerically at |P| = 2, 4, 8, 16, 32, 1024: equal to twelve digits, including the
two special primes (both give exactly 2 at |P| = 2 and 1.037037037037 at |P| = 4). So the Euler products of
Q4(n)/q^(2n) and of sum_h S^2/q^n are **identical**, and the whole of kappa - 8 is a truncation effect. This
is the four-tuple analogue of the product that was identically 1 in section 6, and it is what makes the
experiment well posed rather than a difference of two unrelated constants.

### What Q4 has to be

Inverting kappa gives the value the conjecture must produce:

    Q4 = [kappa nadm base + 2 base sum_h S A - base^2 sum_h S^2 - 2 I(I-1)] q^(3n) / I^4

| n | Q4 required | Q4/q^(2n) |
|---|---|---|
| 8 | 2.2369621333e+05 | 3.413333 |
| 12 | 6.8528709122e+07 | 4.084629 |
| 16 | 1.7902105930e+10 | 4.168159 |
| 18 | 2.8686167357e+11 | 4.174387 |
| 20 | 4.5918895202e+12 | 4.176299 |
| 22 | 7.3480383816e+13 | 4.176876 |

It converges to 4.177120, the Euler product computed independently in section 8. That is a non-trivial
consistency check of the whole framework, passed before any brute force ran. The full table is in
Q4_REQUIRED.txt and the exact inputs in INGREDIENTS.txt (both from the engine, not from a fit).

### The limit question, reduced to one local constant

With D(n) = Q4(n)/q^(2n) - sum_h S(h)^2/q^n,

    kappa(n) = 8 + 4 base D(n),    D(n) = -C(n) n^2/q^n,

and C(n) = 1.469, 1.465, 1.420, 1.389, 1.369 at n = 14, 16, 18, 20, 22. Since base = I^2/q^n is about q^n/n^2,
this gives kappa -> 8 - 4 C_infinity. So the whole limit question is one local constant: C_infinity = 1 gives
kappa_infinity = 4 exactly (Var -> M, the Poisson law of section 7), C_infinity = 1.25 would give 3. C is a
ratio of truncation terms of two divisor sums and contains no prime data at all, so it is computable. That is
what experiment F is for.

## 10. Experiment F, verdicts (2026-12-16)

### F2: PASS, exactly

sum_h A^2 = 2 I(I-1) + sum_(h,k) N4, as exact integers: 12540 = 1740 + 10800 (n=8), 387324 = 19404 + 367920
(n=10), 12783268 = 223780 + 12559488 (n=12). Difference 0 in __int128. The counting multiplicity 24 is right
(4 base points times 6 ordered (h,k) from the three nonzero elements of the subspace).

### Q4(n), confirmed by three independent routes

| n | Q4(n) | Q4/q^(2n) |
|---|---|---|
| 8 | 217456.704274496007 | 3.31812598075 |
| 10 | 4064822.34638666206 | 3.87651667250 |
| 12 | 68412166.716393309 | 4.07768289545 |
| 14 | 1112835981.60401322 | 4.14563708605 |
| 16 | 17898904267.4046763 | 4.16741340128 |
| 18 | 286848123664.308495 | 4.17418957898 |

A sieve-based route and a trial-division route agreed to 17 digits; a third implementation of mine, written
without seeing either, gives 217456.70427450, 4064822.34638681, 68412166.71644910 with identical nonzero-pair
counts (2370, 40194, 652290). The tail constant prod_(deg P >= 3) (1-4/|P|)/(1-1/|P|)^4 = 0.623969749086 was
obtained twice independently, once at 400-digit precision. Q4/q^(2n) rises toward 4.1771, the Euler product of
section 9, as that identity requires.

### F3: FAIL, and this is the result of the experiment

| n | kappa exact | kappa predicted | difference |
|---|---|---|---|
| 12 | 1.19265 | 0.43061 | -0.76204 |
| 14 | 1.87653 | 0.75801 | -1.11852 |
| 16 | 1.92696 | 1.16953 | -0.75743 |
| 18 | 2.13803 | 1.50265 | -0.63538 |

The bar was 0.05. The four-tuple singular series **undercounts**: sum_(h,k) N4 exceeds base4 Q4 by a positive
bias of relative size about 12/q^n (4.7e-5 at n = 18), which in absolute terms is about 50 base^2. That is tiny
as an asymptotic statement and the conjecture is in no trouble as an asymptotic. It is fatal here, because
kappa lives at exactly that order: the bias is 30% of sum_h E^2 at n = 18.

The bias is not sampling noise. Summing 2.7e9 pairs whose individual errors have rms about 1.8 sqrt(pred)
gives a statistical spread of 1.5e6 against a measured bias of 3.35e7: 22 sigma.

**So the variance constant c cannot be derived from the four-tuple conjecture.** It sits one order below what
that conjecture predicts, in the next-order term, and unlike the twin case there is no elementary anchor:
sum_h A = I(I-1) is exact and gave the q/(q-1) sum rule, but sum_h A^2 has no closed form, so the analogous
bias cannot be pinned the same way. This closes the route of section 8 rather than leaving it open, and it
explains why c resisted: section 8 was trying to extract from the conjecture a quantity the conjecture does
not contain.

### F4: FAIL as registered, with the registered exponents confirmed

At n = 22 and 24, over 326 pairs each (de-duplicated by the triple {h,k,h+k}, since (h,k), (k,h), (h,h+k) all
describe the same four-tuple): max |Z4| = 66.74 and 67.49 against the bar 40, rms |Z4| = 20.04 and 17.63
against 12. The exponents were right: dividing out n^-2 gives 2^(alpha n) with alpha = 0.5042 +- 0.0198, and
rms |Z4| is flat in n (18.6, 17.8, 16.1, 19.8, 18.2 at n = 16..24).

My thresholds were wrong because I set them by analogy with the twin statistic and forgot a factor. Since
n I(n) = q^n + O(q^(n/2)), Z4 = sqrt(S4) W to within 0.1%, with W = (N4 - pred)/sqrt(pred), and S4 for an
admissible pair runs from 63.1 to 256.6, so sqrt(S4) is 7.9 to 16.0. The scale-free statistic is clean:
rms W = 1.83, 1.71, 1.57, 1.91, 1.70 at n = 16..24, max |W| = 6.14 and 5.53, near-Gaussian and symmetric.

That gives Var(N4) about 3.3 times Poisson (mean W^2 = 3.72 and 2.90, pooled 3.31). The natural unit explains
most of it: if f is in the set then so are f+h, f+k, f+h+k, so solutions come in whole cosets and N4 = 0 mod 4
(892 of 892 rows). Per coset the dispersion is 3.31/4 = 0.83 +- 0.07, so the four-point counts are mildly
sub-Poisson per orbit, as the twin pairs are (exactly 1/2 in the limit, section 7).

Errors do not correlate with S4 (corr(|W|,S4) = +0.070), with deg h (+0.003), or with whether t^2+t+1 divides
one or three of h, k, h+k (+0.013; it never divides exactly two, any two forcing the third). The one residual
is a common factor of degree >= 3: rms W goes 1.695 -> 1.761 -> 1.928 with the degree of the gcd, about 1.9
standard errors end to end. Suggestive only, and the one thing here worth re-measuring on a larger sample.

Engines: q4bfast.c, q4brute.c, q4bident.c (aggregate and identity), q4point.c with q4pscheck.py (pointwise),
reports Q4_BRUTE.md and Q4_POINT.md.

## 10b. Correction to section 10

The conclusion in section 10, that c cannot be derived from the four-tuple conjecture, is **wrong** and is
corrected here rather than edited away. With the exact Q4(n) for n up to 27 the gap is

| n | 16 | 18 | 20 | 22 |
|---|---|---|---|---|
| kappa - kappa_pred | 0.757 | 0.635 | 0.522 | 0.415 |
| (kappa - kappa_pred) n^2 | 194 | 206 | 209 | 201 |

so the bias is **O(1/n^2)**, about 205/n^2, while c is the coefficient of 1/n. The conjecture therefore does
determine both the limit and c; it fails one order lower than I claimed. What section 10 established that
stands: the relative bias in Q4 is 12.2/q^n (7.1, 11.9, 7.0, 13.4, 11.7, 12.4, 12.5, 12.0 times q^-n at
n = 8..22), it is 22 sigma from zero, and F3 fails its registered 0.05 bar at every n.

## 11. c determined (2026-12-16)

Write the two local sums as expansions in m = n - 2:

    M - sum_h S(h)^2/q^n = (A m^2 + B m + C)/q^n,         A = 0.500000000, B = 6.958179, C = 16.6482
    1 - Q4(n)/(M q^(2n))  = (a m^2 + b m + c + e/m)/q^m,   a = 0.08977480, b = 1.250008(60)

A was computed from the closed form of section 8 by a divisor DP carried to degree 170 and is 1/2 to nine
digits; the fit is stable to six digits over n = 20..78. a has a closed form: the quadruple side's constant
satisfies

    C3 * Chat = 1/16 exactly (0.062500000000 to twelve digits),  hence  4 M a = 24 C3 Chat = 3/2,

with C3 = 0.6239697490864216 the tail product over deg P >= 3 and Chat = 0.1001651123175582 the Mertens-type
constant of the three degenerate families. That identity is not in the agent's own report; it turns a = 3/(8M)
into a derived quantity rather than a fitted one.

Then, with base = I^2/q^n and nadm = q^(n-2) - 1,

    kappa(n) = 8 + 4 base D(n),   D(n) q^n = P m^2 + Q m + R,   P = A - 4Ma,  Q = B - 4Mb,
    kappa(n) = (8 + 4P) + 4(Q - 4P)/n + O(1/n^2).

**P = 1/2 - 3/2 = -1 exactly, so the limit is 8 - 4 = 4.** Direct fits of D(n) q^n from the exact Q4 and the
exact second moment give P = -0.9930, -0.9974, -0.9820, -1.0127 over several windows and fit orders: -1 to
within 1%. So the four-tuple conjecture predicts, with no fitting at the leading order,

    Var(E) -> S(h) I(n)^2/q^n,

the Poisson law of section 7, and the registered side bet F5(a) is **confirmed and now derived**.

(**Superseded by section 12**, where b is derived in closed form: it is 1.2493381, not 5/4, and c is
20 + 16 Sigma = 39.665. The paragraph below is left as it stood.)

For c, with b = 5/4 (agent C's fit is 1.250008 +- 0.00006; I could not derive it, and my own isolation of it
from the exact Q4 gives 1.20 to 1.24 over different windows, an ill-conditioned four-parameter fit, so treat
5/4 as strongly suggested rather than established):

    c = -4(Q - 4P) = 4(4Mb - B - 4) = **39.71 in kappa units, 9.93 in lambda units**,
    kappa(n) = 4 - 39.7/n + O(1/n^2),   Var(E)/M = 1 - 9.93/n + O(1/n^2).

Measured, fitting the twelve exact kappa values with the limit forced to 4: c = 40.62 (lambda units 10.16),
and the direct fit of D gives 41.6. Prediction and measurement agree to 2%.

**F5(b) FAILS.** c0 = 8 was an artifact of a one-parameter fit: n(4-kappa)/4 drifts 8.29 -> 9.20 because the
1/n^2 term is large and positive (+118/n^2). The drift is now fully explained: at n = 26 the one-parameter
estimate should read 9.93 - 118/(4*26) = 8.80 against the measured 8.86. So the apparent "c0 = 8.1, c = 8.8,
and a local function of h" of section 8 was one constant seen through a 1/n^2 haze. The per-class spread
(9.2 for t^2+t+1 against 8.0 generic) may be the same artifact; F5(c) is not resolved either way.

### Where this leaves the programme

The two-point conjecture gives the mean and, through the sum rule, its exact bias q/(q-1). The four-point
conjecture gives the variance: the limit exactly (Var -> M) and the 1/n coefficient to 2%, and it is itself
measurably wrong only at 1/n^2, where a positive bias of 12.2 q^-n relative sits. One closed form is missing,
b = 5/4, and one new one was found, C3 Chat = 1/16.

## 12. b derived in closed form, and it is not 5/4 (2026-12-16)

Asked to derive b = 5/4. b is now derived, exactly, and **it is 1.2493380881, not 1.25**. On the way, three
quantities that were numerical become theorems and c becomes a closed form.

### The master identity

The zeta function of F2[t] is prod_P (1 - |P|^(-s))^(-1) = 1/(1 - 2^(1-s)), that is, with u marking degree,

    sum_{d>=1} I(d) sum_{k>=1} u^(dk)/k = -log(1 - 2u) = sum_{d>=1} (2u)^d/d,

an identity of analytic functions on |u| < 1/2. Term by term in d the two sides differ, but the difference
sums to zero, and each term is O(2^(-d/2)/d) uniformly on [0, 1/2], so the limit u -> 1/2 may be taken
inside:

    **sum_{d>=1} [ sum_{k>=1} I(d) 2^(-dk)/k - 1/d ] = 0.**

Everything below is this identity plus Mobius inversion. Two immediate consequences, both previously
numerical:

* **C3 * Chat = 1/16 exactly.** With 1 + alpha_d + beta_d = (q-1)^2/(q(q-4)) and v_d = (q-4)q^3/(q-1)^4 the
  product telescopes to prod (q/(q-1))^(2 I(d)), and the identity turns the remaining exponential into
  (16/9) e^(-3) e^(3) (3/16)^2 = 1/16. So 4 M a = 24 C3 Chat = 3/2 and P = -1 are exact, not twelve digits.
* **S0^2 Y(1) = 1 exactly, hence A = 1/2 exactly** (section 11 had nine digits from a degree-170 DP). Same
  mechanism: the S0^2 and Y(1) products telescope to prod (q/(q-1))^(2 I(d)) over deg P >= 2, and the
  d = 1 term of the identity supplies 16 e^(-2) e^(2-4log2) = 1.

### Both defects are two sums over one coefficient sequence

**Second moment, exactly.** With X(z) = prod_{deg P >= 2} (1 + e_P z^(deg P)), e_P = (2|P|-3)/(|P|-2)^2, and
x_k = [z^k] X (the sum over squarefree d of degree k of prod e_P), the section 8 divisor sum is exactly

    q^n (M - sum_h S(h)^2/q^n) = S0^2 [ sum_{k<=m} x_k + sum_{j>=1} 2^(-j) x_(m+j) ],   m = n-2.

The partial sum is T(m), the tail is 2^m (B(inf) - B(m)): one truncation of one divisor sum, seen twice.

**Quadruple sum, asymptotically.** Let Psi(z) be the configuration generating function in which the
h-role prime degree and the gcd-role prime degree are tracked by z and the k-role and (h+k)-role primes are
damped by 1/|P|:

    Psi(z) = ((80 z^2 + 64)/81) prod_{d>=3} (1 + 4/(q(q-4)) + ((2q-3)/(q(q-4))) z^d)^(I(d)),  q = 2^d,

psi_k = [z^k] Psi. Then, with E(n) = T(n) - 2^(2m) Phi as in Q4_DP.md,

    -E(n)/2^m = 3 [ sum_{k<=m-1} psi_k + sum_{j>=0} 2^(-j) psi_(m+j) ] + o(1).

The first sum is the three degenerate families of section 4.5 of Q4_DP.md (the h = 0 family has p free up to
degree m - 1 - deg w, which is why the box is the triangle deg p + deg w <= m - 1), the second is the
truncated configurations -2^(2m)(Phi - Phi_valid). They are the same coefficients because

    **Theta(z) = Psi(z/2) exactly**,

where Theta is the generating function of the truncated-configuration weights: every role weight picks up
exactly one factor 1/|P| relative to Psi, the degree-2 prefactor included ((80z^2+64)/81 -> (20z^2+64)/81).
The regime-2 deviation, the +2 of inclusion-exclusion and every boundary term dropped are O(poly(m)), hence
o(2^m).

### The same double pole, with the same logarithmic derivative

Both generating functions have a double pole at z = 1, because sum_d I(d) (2/|P|) z^d = -2 log(1-z) + O(1).
Write A(z) = (1-z)^2 Psi(z) and Y(z) = (1-z)^2 X(z). Subtracting (2/d) z^d term by term:

    log A(z) = log((80z^2+64)/81) - 2z - z^2 + sum_{d>=3} [ I(d) log(1 + alpha_d + beta_d z^d) - (2/d) z^d ],
    log Y(z) = -2z + sum_{d>=2} [ I(d) log(1 + e_d z^d) - (2/d) z^d ].

Differentiating at z = 1, both local factors reduce to the **same** rational function, because
beta_d/(1 + alpha_d + beta_d) = e_d/(1 + e_d) = (2q-3)/(q-1)^2, and the two leftover constants agree
(10/9 - 4 on the quadruple side against -2 plus the d = 2 term 10/9 - 2 on the second-moment side):

    A'(1)/A(1) = Y'(1)/Y(1) = -2 + sum_{d>=2} [ I(d) d (2q-3)/(q-1)^2 - 2 ].

That sum has a closed form. Since (2q-3)/(q-1)^2 = sum_{j>=1} (3-j) q^(-j) and
sum_{j|N} (3-j) mu(N/j) = 3[N=1] - phi(N) (Euler's identity sum_{d|N} d mu(N/d) = phi(N)), inverting
sum_d I(d) d w^d = sum_k mu(k) 2 w^k/(1-2w^k) and regularising the single divergent term gives

    **A'(1)/A(1) = Y'(1)/Y(1) = -2 - 2 Sigma,   Sigma = sum_{N>=2} phi(N)/(2^N - 2) = 1.2290890286918814**

(equivalently 2 Sigma = sum_{K>=1} phi(K+1)/(2^K - 1); the companion Lambert sum
sum_{N>=1} phi(N)/(2^N - 1) = 2 is elementary, this one is not).

This is the four-point / two-point local identity of section 9 carried one order further. There the two
Euler products were equal, which fixed the m^2 coefficients; here the two logarithmic derivatives are equal,
which fixes the m coefficients. That is why c collapses to a single constant.

### The four coefficients

From psi_k = Chat(k+1) - A'(1) + o(1) and x_k = Y(1)(k+1) - Y'(1) + o(1):

| | m^2 | m |
|---|---|---|
| second moment | A = S0^2 Y(1)/2 = **1/2** | B = S0^2(5/2 Y(1) - Y'(1)) = **9/2 + 2 Sigma** = 6.9581780574 |
| quadruple, absolute | 3 Chat/2 | 15 Chat/2 - 3 A'(1) = Chat(27/2 + 6 Sigma) = 2.0909000599 |
| quadruple, relative | a = 3/(8M) | b = (27/2 + 6 Sigma)/(4M) = **1.2493380881** |

**b is not 5/4.** The 5/4 of section 11 came from the relative line of Q4_DP.md, which is inconsistent with
that same report's absolute fit: 2.09102/Phi = 1.24940, not the 1.250008 printed beside it (its a/Phi and
c/Phi are both right, so it is one slipped numerator). My derived absolute b = 2.0909001 sits 1.2 of that
report's own error bars from its fit, and 0.05 percent below 5/4.

### c, exactly, with M cancelling

    P = A - 4Ma = 1/2 - 3/2 = -1,    Q = B - 4Mb = (9/2 + 2 Sigma) - (27/2 + 6 Sigma) = -9 - 4 Sigma,
    kappa(n) = (8 + 4P) + 4(Q - 4P)/n + O(1/n^2),

    **kappa_infinity = 4,   c = -4(Q - 4P) = 20 + 16 Sigma = 39.6654244591**,
    **kappa(n) = 4 - (20 + 16 Sigma)/n + O(1/n^2),   Var(E)/M = 1 - (5 + 4 Sigma)/n,  5 + 4 Sigma = 9.9163561148.**

M, Phi, C3, Chat, S0 and Y(1) all cancel out of c. What is left is one Lambert-type constant over the
totient.

### Checks, all against exact data, nothing fitted

* **End to end.** D(n) q^n = Q4(n)/q^n - sum_h S(h)^2 from the exact Q4 (Q4_DP.md) and the exact divisor DP,
  against -m^2 + Qm with the closed-form Q:

| n | 12 | 16 | 20 | 23 | 25 | 27 |
|---|---|---|---|---|---|---|
| D q^n | -270.9737 | -423.9597 | -607.7707 | -766.5358 | -882.3715 | -1006.2052 |
| D q^n - (-m^2 + Qm) | -31.8102 | -33.1307 | -33.2763 | -33.2923 | -33.2953 | -33.2963 |

  The difference converges to the constant R = -33.2963, with successive differences down to 2.5e-4. P = -1
  and Q = -9 - 4 Sigma are therefore confirmed by exact arithmetic with no fit anywhere, and R is consistent
  with C - 4M c_rel = 16.6483 - 49.944 = -33.296 computed from the two constant terms separately.
* **The quadruple asymptotic.** -E(n)/2^m against 3[partial + tail]: difference 0.984, 0.166, 0.0220,
  0.00250, 0.000258, 0.0000444 at n = 8, 12, 16, 20, 24, 27, i.e. vanishing, so the identification of the
  two sums is right at the constant-term level too and not only for m^2 and m. It also corrects the
  constant: c_abs = 5.0027, not the 4.9507 fitted in Q4_DP.md.
* **Coefficient asymptotics.** psi_k - [Chat(k+1) - A'(1)] = 1.1e-2, 1.9e-4, 8.0e-8, -9.5e-12, -5e-15 at
  k = 10, 20, 40, 60, 80; x_k - [Y(1)(k+1) - Y'(1)] = 1.0e-2, 1.7e-4, 7.2e-8, -8.5e-12, -1.3e-14 likewise.
* **A and B from the exact identity**, by differencing q^n(M - sum_h S^2/q^n) in m: A = 0.500000000000 and
  B = 6.958178057 at m = 80, 100, 120 against the closed forms 1/2 and 6.958178057384.
* **The divisor DP against the sieve.** sum_h S(h)^2 from X(z) against the engine's value in
  INGREDIENTS.txt: ratio 1.000000000005 at every n from 8 to 22.
* **The two telescoping identities numerically.** C3 Chat = 0.06250000000000004 and
  S0^2 Y(1) = 1.0000000000000016 in double precision.
* **The totient closed form.** -2 - 2 Sigma = -4.458178057383763 against the direct prime-degree sum
  -4.458178057383762 (and 8/9 - 2 Sigma against its own direct sum to 1.8e-15).

### What is still measured, and what this changes

The 2 percent gap of section 11 stands and is now entirely on the measurement side: c = 39.665 derived,
against 40.62 from fitting the twelve exact kappa values with the limit forced and 41.6 from a direct fit of
D. Those fits absorb R = -33.3 and the conjecture's own +205/n^2 into the 1/n slot over a window that is too
short to separate them; the derived value is confirmed by the exact D(n) table above, which contains no fit.
With the limit 4 and the slope 20 + 16 Sigma both derived, the only fitted quantity left anywhere in
sections 9 to 12 is the constant term, and that one does not enter c.

Engines: bderive.py (quadruple side, Psi, Chat, A'(1), the phi(N) sum, the comparison with exact E(n)),
bderive2.py (second-moment side, X, Y(1), Y'(1), A and B by differencing, the end-to-end table).

## 13. The 1/n^2 term (2026-12-16)

Asked to derive the 1/n^2 term as well. It splits into three pieces of different status, and that split is
the result: one piece is now exact, one reduces to a quantity of a different family, and one is the failure
registered as F3. First, a theorem that makes the first piece easy.

### Psi(z) = kappa0 X(z): the quadruple generating function IS the divisor one

Section 12 found three agreements between the four-point configuration sum and the two-point second moment:
equal Euler products (section 9), equal values at z = 1 up to a constant, equal logarithmic derivatives.
They are all one fact. Per prime of degree d >= 3,

    beta_d = e_d (1 + alpha_d),   so   1 + alpha_d + beta_d z^d = (1 + alpha_d)(1 + e_d z^d),

which is a two-line check: e_d(1+alpha_d) = [(2q-3)/(q-2)^2][(q-2)^2/(q(q-4))] = (2q-3)/(q(q-4)) = beta_d.
At the degree-2 prime the same thing holds with the weight that must take a role:
(80 z^2 + 64)/81 = (64/81)(1 + (5/4) z^2) and e_2 = 5/4. Hence

    **Psi(z) = kappa0 X(z),   kappa0 = (64/81) prod_{d>=3} (1 + alpha_d)^(I(d)) = 1.1117308252433988**,

and since Chat = A(1) = kappa0 Y(1) = kappa0/S0^2, the constant is kappa0 = Chat S0^2 = S0^2/(16 C3).
Checked numerically: psi_k/x_k = 1.111730825243399 at k = 0, 2, 3, 5, 10, 25, 50, 100, 150, 200, equal to
kappa0 to the last bit in every case.

Together with the bracket identity of section 12 (the j = 0 term of the tail is exactly the missing k = m
term of the partial sum, so the two brackets are the same number), this gives the whole asymptotic at once:

    **-E(n)/2^m = 3 Chat [ A m^2 + B m + C ] + o(1)**, and therefore
    **D(n) q^n = -2 q^n (M - sum_h S(h)^2/q^n) + o(1) = -2(A m^2 + B m + C) + o(1).**

The four-point side contributes no independent constant at any order. Note this also kills the e/m term
that Q4_DP.md fitted (0.61 +- 0.05): the second-moment identity is exact with remainder O(rho^(-m)), not
O(1/m), so that term was the fit absorbing the dropped boundary and regime-2 pieces.

### The constant term C, in closed form

With Lambda_k = (log Y)^(k)(1) and the expansion of section 12 carried one order further,

    sum_{k<=m} x_k = Y(1) m^2/2 + (3Y(1)/2 - Y'(1)) m + (Y''(1)/2 - Y'(1) + Y(1)) + O(rho^(-m)),
    C = S0^2 (Y''(1)/2 - 2 Y'(1) + 4 Y(1)) = 4 - 2 Lambda_1 + (Lambda_2 + Lambda_1^2)/2
      = 8 + 4 Sigma1 + Lambda_2/2 + 2(1 + Sigma1)^2.

Lambda_2 goes the same way as Lambda_1. Differentiating log Y twice at z = 1, each prime contributes
d(d-1)w_d - d^2 w_d^2 with w_d = (2q-3)/(q-1)^2, so with (2q-3)/(q-1)^2 = sum_j (3-j) q^(-j),
w_d^2 = sum_J c_J q^(-J) and c_J = (J-1)(J^2-17J+54)/6, and with
sum_{d} I(d) d^2 v^d = sum_k mu(k) 2k v^k/(1-2v^k)^2 (Mobius inversion of the von Mangoldt identity),
grouping by N = Jk gives

    **Lambda_2 = 2 + 2 Sigma1 + sum_{N>=2} [2^(N+1)/(2^N - 2)^2] G(N),
      G(N) = sum_{J|N} mu(N/J)(N/J) h(J),   h(J) = (72 - 77J + 18J^2 - J^3)/6
      = -12.411558535922968**

against the direct prime-degree sum -12.411558535922959 (9e-15). For N >= 2 the same G is
3 prod_{p|N}(1-p) - sum_{J|N} c_J mu(N/J)(N/J). Hence

    **C = 16.648252642475075**

against 16.648252638 from differencing the exact divisor DP in section 12 (the DP is the less precise of
the two).

### The 1/n^2 of the divisor part, exactly, and it terminates

Because D q^n is a quadratic in m up to exponentially small terms, and m = n-2, the whole thing is a
*finite* expansion in 1/n:

    8 + 4 base D = 8 - 8(A m^2 + B m + C)/n^2 = (8 - 8A) - 8(B - 4A)/n - 8(C - 2B + 4A)/n^2, exactly,

no 1/n^3 term at all. So

    **d2_D = -8(C - 2B + 4A) = 56 + 32 Sigma1 - 8C = -8 - 16(1 + Sigma1)^2 - 4 Lambda_2
          = -37.8551722216604.**

Verified against the exact Q4 and the exact divisor DP. The raw residual (8 + 4 base D - 4 + c/n) n^2
oscillates with the parity of n, which is entirely the deficit of I(n): with
eps_n = 1 - n I(n)/q^n (eps = 2^(-n/2) for even n, 2^(-n/3) at n = 27, only 2^(1-n) for n prime),
subtracting 8(2 eps - eps^2)(A m^2 + B m + C) removes the oscillation completely:

| n | 16 | 19 | 22 | 24 | 25 | 26 | 27 |
|---|---|---|---|---|---|---|---|
| raw | -23.969 | -37.639 | -35.043 | -36.140 | -37.844 | -36.930 | -37.824 |
| corrected | -37.197 | -37.656 | -37.825 | -37.842 | -37.851 | -37.852 | -37.8545 |

monotone to d2_D = -37.85517, gap 6.6e-4 at n = 27, which is 4 times the remainder of the quadruple
asymptotic. Five digits, from exact data, with nothing fitted.

### kappa has a second source at 1/n^2, and it is not elementary

kappa is the mean square of E = A - base S, so it carries the cross term sum_h S A. Exactly,

    kappa_pred = 2I(I-1)/(nadm base) + base q^n D/nadm - 2 sum_h S E/nadm
               = 8 + 4 base D - 8 kappa_sr M/n^2 + O(1/n^3) + O(n q^(-n)),
    kappa_sr := q^n [ sum_h S A/(base sum_h S^2) - 1 ],

the first term because 2I(I-1)/(nadm base) = 8 - 8/I + 32/q^n. Checked: kappa_pred computed exactly from
the engine's ingredients minus (8 + 4 base D) gives -0.257749, -0.205162, -0.170573, -0.141691 at
n = 16, 18, 20, 22 against -8 kappa_sr M/n^2 = -0.258070, -0.205572, -0.170776, -0.141793. So the second
source is real and of exactly this order.

kappa_sr is the S-weighted sum rule, and unlike the j = 0 rule it is not a divisor sum. Expanding
S(h) = S0 sum_{d | h'} prod_{P|d} 1/(|P|-2) and swapping,

    sum_h S A = S0 sum_{deg d <= m-1} w_d [ sum_(r mod d) N_r(d)^2 - I ],   w_d = prod_{P|d} 1/(|P|-2),

with N_r(d) the number of irreducibles of degree n congruent to r mod d. **That is the second moment of
irreducibles in arithmetic progressions**, the Keating-Rudnick variance, at fixed q = 2. Its main term is
elementary and cancels: with N_r ~ I/Phi(d),

    S0 sum_d w_d/Phi(d) = 4 prod_{deg P >= 2} [ q(q^2 - 3q + 3)/(q-1)^3 ] = M   exactly,

the same local average that gives M in section 7 of Q4_DP.md. What is left is the variance itself, which at
fixed q is open (Katz's equidistribution needs q -> infinity; over F2 the cross terms of the L-function
zeros do not visibly cancel). So kappa_sr is measured, not derived:

| n | 14 | 16 | 18 | 20 | 22 |
|---|---|---|---|---|---|
| kappa_sr | 1.9879 | 1.9770 | 1.9932 | 2.0442 | 2.0537 |

drifting upward by 0.07 over that range. Beyond n = 22 the measurement is not usable: the engines carry
S0 = 3.3315135397 to eleven digits and kappa_sr is q^n times a relative quantity, so the truncation alone
costs 0.34 at n = 27 (the raw figure 1.687 corrects to 1.349, with another +-0.1 from double rounding in
the S array). Taking kappa_sr = 2:

    -8 kappa_sr M = -66.834,    **d2(kappa_pred) = -37.855 - 66.834 = -104.69**.

### And the measured kappa has a third

Finally kappa itself is not kappa_pred: by F3 the four-tuple conjecture undercounts by a relative 12.2/q^n,
which is +210/n^2 in kappa (section 10b measured about 205). So the 1/n^2 coefficient of the measured kappa,
about +105 (the exact values give 104, 111, 108, 97 at n = 16, 18, 20, 22), decomposes as

| piece | value | status |
|---|---|---|
| divisor sums, both sides | -37.855 | **derived exactly**, closed form in Sigma1 and Lambda_2 |
| S-weighted sum rule, -8 kappa_sr M | -66.8 | reduced to the AP variance at q = 2, measured kappa_sr = 2.0 +- 0.05 |
| four-point conjecture's own error | +210 | the registered failure F3, not derivable from the conjecture |

### Verdict

**The 1/n^2 term cannot be derived from the two-point plus four-point hierarchy, and this is a result rather
than a gap.** F3 established that the four-tuple conjecture's error is nonzero at exactly this order, 22
sigma from zero, so no amount of work on its main term reaches 1/n^2; and the cross term brings in the
variance of irreducibles in arithmetic progressions, which is a different open problem at fixed q. The 1/n
coefficient 20 + 16 Sigma1 is the last one the hierarchy determines, and section 12 derived it.

What is derived here is everything on the divisor side: the factorization Psi = kappa0 X, which makes every
coefficient of the four-point defect a constant times the corresponding coefficient of the second moment;
the constant term C = 16.6482526425 in closed form; and the exact, terminating 1/n^2 contribution
-8 - 16(1+Sigma1)^2 - 4 Lambda_2 = -37.8551722217, confirmed to five digits against exact data. The natural
next experiment is now obvious and well posed: measure the Keating-Rudnick variance at q = 2 directly
(sum_r N_r(d)^2 by modulus d), which the existing engines can do, and which would settle kappa_sr.

Engine: n2derive.py.

### Correction to section 13 (2026-12-16, after ronde5 experiment H)

Two statements in section 13 about kappa_sr at n = 27 were wrong, both arithmetic slips of mine:

* The 11-digit S0 costs 2.5138e-12 x 2^27 = 3.4e-4 in kappa_sr at n = 27, not 0.34. The raw 1.687 was right
  and my "corrected" 1.349 was wrong.
* The double S array has no relevant rounding bias (two independent routes, one in float128 without any S
  array, agree to 1.5e-8); the +-0.1 I assigned was too large by about 10^7.

So the measurement was never precision-limited. What ronde5/h_kr found instead is that kappa_sr(n) has no
limit: 1.988, 1.905, 1.977, 1.977, 1.993, 1.787, 2.044, 2.159, 2.054, 1.884, 1.788, 2.041, 2.205, 1.686 at
n = 14..27, i.e. 2 + F(n) with F almost periodic (rms 0.14), coming from moduli of degree 4 to 12 whose
L-function zeros keep fixed-size cross terms at fixed q. The S-weighted piece of the 1/n^2 coefficient is
therefore not a constant but -66.8 on average with an oscillating part of about +-10. See ronde5/h_kr.
