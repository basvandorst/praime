# Round 4, experiment B: the error term of Hardy-Littlewood over F2
Pre-registered 2026-12-15, before any code of this round ran. Nothing below is edited after running;
deviations are reported, not removed.

## Why this quantity
Round 1 (E1) tested only the main term of the twin-irreducible count over F2 and found it right to
0.03% at degree 26-29. Over fixed q = 2 the Hardy-Littlewood asymptotic is an open conjecture
(Sawin-Shusterman need q large), so the interesting unmeasured object is the error term:
how large is A(n,h) - main(n,h), and does it carry any structure beyond the singular series.

## Definitions
A(n,h) = #{f monic of degree n over F2 : f and f + h both irreducible}, ordered, so every unordered
twin pair is counted twice.

I(n) = (1/n) sum_{d|n} mu(d) 2^(n/d), the exact irreducible count.

Admissible shifts (derived, not fitted): an irreducible f of degree n >= 2 over F2 has f(0) = f(1) = 1,
so f and f+h both irreducible forces h(0) = h(1) = 0, i.e. t(t+1) | h. For every other h, A(n,h) = 0
exactly. The shift set is therefore h = t(t+1)*g, g nonzero.

S(h) = prod_{P | h} 1/(1 - 1/|P|) * prod_{P not| h} (1 - 2/|P|)/(1 - 1/|P|)^2, over monic irreducible P.
With t | h and t+1 | h the two norm-2 primes contribute 4; all products summed as log1p terms
(round 1's lesson). S depends only on the squarefree kernel of h.

Main term: M(n,h) = S(h) * I(n)^2 / 2^n.  (The textbook form S(h) 2^n/n^2 differs from this by
O(2^(n/2)/n^2), a factor n below the residual scale tested here; both are reported.)

Residuals:
  Z(n,h) = n * (A - M) / 2^(n/2)          scale-free, tests the exponent
  z(n,h) = (A - M) / sqrt(M)              Poisson z-score, tests dispersion

## Grid
n = 16..30 with all 1023 admissible h of degree <= 11 (g nonzero, deg g <= 9).
n = 31, 32 with the 63 admissible h of degree <= 7, if memory and time allow; a run not done is
reported as not-run, never as a fail.

## Predictions and pass rules

B0  Validation. A(n, t^2+t) reproduces round 1's e1.txt exactly for n = 16..29, and A(n,h) = 0 for
    every inadmissible h tested (a spot check of 20).  PASS: both.

B1  Square-root cancellation. Fitting |A - M| = c * 2^(theta n) / n by least squares on log2 over
    n = 20..30 (RMS over shifts per n) gives theta = 0.5 +- 0.05, and max_h |Z(n,h)| <= 20 at every n.
    PASS: both.

B2  Dispersion is sqrt(2), not 1. Each unordered pair is counted twice, so if the pairs behave like
    a Poisson process the ordered count A = 2B has variance 2M and z has standard deviation sqrt(2).
    PASS: sd_h z(n,h) is within 1.414 +- 0.20 for every n in 24..30, with no monotone trend in n.
    (A value near 1 would mean the doubling is absent; below 1 would mean sub-Poisson rigidity, which
    rounds 1 and 2 found in every other prime statistic.)

B3  All shift dependence sits in S(h). At n = 28 and n = 30, over the 1023 shifts, |corr(z, deg h)|,
    |corr(z, omega(h))| and |corr(z, ln S(h))| are each <= 0.15.  PASS: all six.

B4  No secondary term. mean_h z(n,h) lies within +-2 sd/sqrt(1023) of 0 for at least 11 of the 15 n
    in 16..30.  PASS as stated.

B5  Gaussian shape. At n = 28 and 30 the distribution of z over shifts has |skewness| <= 0.3 and
    |excess kurtosis| <= 0.5.  PASS: all four.

Side bets, no pass rule: the constant c of B1 lands in [1, 3] after the n^-1; the two shifts
h = t^2+t and h = t^3+t (kernel t(t+1) and t(t+1)^2... ) with equal S(h) have residuals that are
uncorrelated rather than equal; and the largest |z| over all (n,h) stays below 5.

## Engine
f2twin.c: bitset sieve of the irreducibles of degree n (products g*m over irreducible g of degree
d <= n/2, Gray code over m), then per shift count = sum over 64-bit words of
popcount(B[w] & xorpermute(B[w ^ (h>>6)], h & 63)). Memory 2^n bits (512 MB at n = 32).

---

# Round 4, experiment C: the Walsh spectrum of irreducibility over F2
Pre-registered 2026-12-15 after experiment B was run and before any spectrum was computed.
C exists because B2 failed: the registered dispersion sqrt(2) is wrong, and the explanation below
was derived from B's numbers, so C1-C3 are a test of that explanation on data B never touched,
and C5 is a fresh-data test of the law itself.

## The object
u(f) = 1[f irreducible] - I(n)/2^n for monic f of degree n, indexed by its 2^n low coefficients.
Walsh (additive character) transform uhat(a) = sum_f u(f) (-1)^(a.f), uhat(0) = 0.
The twin count satisfies exactly A(n,h) - I(n)^2/2^n = sum_f u(f)u(f+h) = (1/2^n) sum_a uhat(a)^2 (-1)^(a.h),
so the twin counts of experiment B are the Fourier coefficients of the squared spectrum: the whole of B
is one slice of this object. Parseval is exact: mean_a uhat(a)^2 = I(n) - I(n)^2/2^n.

## The explanation to be tested
The singular series S(h) is the Bragg part of the spectrum (frequencies dual to the small primes);
the error term is the diffuse part. If the diffuse coefficients are Gaussian with the Parseval variance,
then mean uhat^4 = 3 (mean uhat^2)^2 and therefore
   Var_h (A - M) = (1/2^(2n)) sum_a uhat(a)^4 = 3 I(n)^2 / 2^n,   i.e.  sd(z) = sqrt(3/S(h)).
B measured Var/(I^2/2^n) = 2.80, 3.13, 2.98, 2.84, 3.03 at n = 28..32, so this is consistent but
inferred, not tested.

## Predictions and pass rules

C1  Parseval. mean_{a != 0} uhat(a)^2 equals I(n) - I(n)^2/2^n to machine precision, n = 20, 22, 24, 26.
    PASS: relative error < 1e-9 (an exactness check on the transform, not on nature).

C2  Gaussian fourth moment. With the Bragg frequencies excluded (defined below), the diffuse spectrum has
    kappa = mean uhat^4 / (mean uhat^2)^2 = 3.00 +- 0.15 at n = 24 and 26, and no trend over n = 20..26.
    PASS: both.

C3  The identity. (1/2^(2n)) sum over diffuse a of uhat^4, divided by I(n)^2/2^n, reproduces experiment B's
    measured Var(w) at the same n within 15%.  PASS as stated.

C4  Bragg peaks are the sieve. The frequencies with |uhat| > 10 sqrt(I(n)) are exactly the nonzero elements
    of the group generated by the duals of the conditions P | f for irreducible P of degree <= 3, i.e. the
    peaks sit at the sieve's frequencies and nowhere else. Their amplitudes follow the Ramanujan law
    |uhat(a)|/I(n) = prod over the primes P entering a of 1/(|P| - 1).
    PASS: the peak set matches exactly, and every peak amplitude is within 5% of that product.

C5  Fresh-data test of the law, over F3, which B never touched and where S(h) has a wider range and every
    shift is admissible. Twin counts for q = 3, n = 12..16, all shifts h of degree <= 5 (243 shifts, minus h = 0).
    PASS: sd_h z(n,h) = sqrt(3/S_3(h)) within 10% at n = 15 and 16, where S_3 is the F3 singular series;
    and the dispersion is below the Poisson value 1 at every n (sub-Poisson, with the deficit explained
    by S rather than fitted).

Side bets, no pass rule: the diffuse spectrum is Gaussian in shape as well as in its fourth moment
(|skew| < 0.05, |excess kurtosis| < 0.1 over the 2^n coefficients); the low-degree deficit of B's Var(w)
(1.96 at n = 16 against 3) is the Bragg tail, so excluding primes of degree <= 4 instead of <= 3 raises
kappa at n = 20; and the largest diffuse coefficient over all a grows like sqrt(n I(n)) (the Weil bound
times a logarithm), not like I(n).

---

# Round 4, experiment C6: where the error term comes from
Pre-registered 2026-12-15, after C1-C4 ran and before any fold was computed.

The 1023 shifts of experiment B are exactly the nonzero elements of the 10-dimensional subspace
V = span{ t(t+1) t^j : j = 0..9 }. Therefore, exactly,
   A(n,h) - I^2/2^n = (1/2^n) sum_{labels} G(label) (-1)^(label.c),  G(label) = sum_{a: label(a)=label} uhat(a)^2,
with label(a) the 10 bits (a.v_1, ..., a.v_10): B's whole data set is one Walsh transform of size 1024 of
the folded spectrum. Splitting the fold by frequency class splits the twin count additively.

Classes: A = the group generated by the duals of primes of degree <= 3 (1023 frequencies);
B = frequencies outside A with |uhat| > 3 sqrt(I) (the quartic and higher peaks); C = all the rest.

C6a Exactness. The reconstruction reproduces every one of B's 1023 counts at n = 24 exactly (integers).
    PASS: all 1023 agree.

C6b Where the mean comes from. The singular series part, S(h) I^2/2^n - I^2/2^n, is reproduced by classes
    A and B together to within 2% in the standard deviation over the 1023 shifts, i.e. the mean structure
    is the peaks and nothing else.  PASS as stated.

C6c Where the error comes from. Two competing hypotheses, registered together because I do not know which:
    H1 "sieve tail": the residual E = A - S(h) I^2/2^n is dominated by class B (the peaks of primes of
       degree >= 4, where the finite sieve stops matching the infinite product).
    H2 "background": it is dominated by class C (the structureless part of the spectrum).
    DECISION: whichever class, removed from the fold, drops Var(E) by more than half; if neither does,
    both are refuted and the error is a cross term.

Side bet, no pass rule: it is H1, and the variance constant kappa ~ 3 is therefore a property of the
sieve's tail rather than of any random-like background, which would also explain why kappa drifts upward
with n (more prime degrees fit under n/2).

# Experiment F: Hardy-Littlewood for quadruples at fixed q (registered 2026-12-16, before any computation)

## Why

Sections 1-6 tested the two-tuple conjecture over F2 and found it holds to 0.24% with an exactly
determined bias (the sum rule, q/(q-1)). Section 7 found the variance law Var(E) = S(h) I^2/q^n (1 - c/n)
and section 8 showed c is not reachable by measurement: the limit K is not pinned (rms flat for
K in [3.60, 4.18]) and c is a local function of h (8.1 generic, 9.2 for t^2+t+1, 8.8 on average).

The exact identity behind kappa is

    sum_(h != 0) A(n,h)^2 = 2 I(I-1) + sum_((h,k) : 0,h,k,h+k distinct) #{f : f, f+h, f+k, f+h+k all irreducible}

(each 4-element coset of a 2-dimensional subspace is counted 24 times on both sides: 3 pair-splittings x 2 x 2 x 2).
So kappa is determined by the four-point correlation, and conversely the exactly known kappa(16..27)
measures it. Feeding in the four-tuple conjecture

    #{f : f + {0,h,k,h+k} all irreducible} = S4(h,k) I^4/q^(3n) + error,
    S4 = prod_P (1 - nu_P/|P|)/(1 - 1/|P|)^4,  nu_P = #classes of {0,h,k,h+k} mod P in {1,2,4},

turns the comparison into a test of Hardy-Littlewood at the next level, at fixed small q, which is exactly
the regime Sawin-Shusterman cannot reach. The local factors are forced: |P|^3/(|P|-1)^3 if P divides both
h and k, |P|^3(|P|-2)/(|P|-1)^4 if it divides exactly one of h, k, h+k, |P|^3(|P|-4)/(|P|-1)^4 if none,
which vanishes at |P| = 4 and is zero at |P| = 2, so both h and k are divisible by t(t+1) and t^2+t+1 must
divide one of h, k, h+k.

## What will be computed

Q4(n) = sum over pairs (h,k), deg h, deg k < n, with 0, h, k, h+k distinct, of S4(h,k), exactly:
by direct enumeration for n <= 18 and by a divisor-sum DP over prime degrees for n up to 27. Then

    kappa_pred(n) = [2 I(I-1) + (I^4/q^(3n)) Q4(n) - 2 base sum_h S A + base^2 sum_h S^2] / (nadm base)

against the exact kappa(n) of section 7. Also a pointwise test: exact four-point counts for selected (h,k)
against S4(h,k) I^4/q^(3n).

## Predictions and pass rules

- **F1 (validation).** The DP reproduces brute-force Q4(n) to 8 significant digits for every n where both
  run. Any disagreement beyond that = FAIL, and no later number from the DP counts.
- **F2 (the identity).** Brute-force four-point counts summed over (h,k) reproduce sum_h A^2 - 2I(I-1)
  exactly (integer equality) at n = 8, 10, 12. Exact = PASS, anything else = FAIL (and the factor 24 is wrong).
- **F3 (the conjecture, aggregate).** |kappa_pred(n) - kappa(n)| <= 0.05 for n = 14, 16, 18, 20, 22, 24.
  PASS = the four-tuple conjecture holds at fixed q = 2 at this precision. I expect this to pass; if it
  fails by more than 0.2 and the validations F1, F2 pass, that is the more interesting outcome and must be
  reported as such, not patched.
- **F4 (the conjecture, pointwise).** For at least 200 pairs (h,k) at n = 22 and n = 24, the normalised
  error Z4 = n^2 (count - S4 I^4/q^(3n))/q^(n/2) satisfies max |Z4| <= 40 and rms |Z4| <= 12. This mirrors
  the twin result (max |Z| = 7.50 for Z = n(A-M)/2^(n/2)); the exponents n^2 and n/2 are the registered
  guess and may themselves be wrong, in which case the scaling exponent is to be fitted and reported.
- **F5 (c, the point of the exercise).** Expanding the DP's truncation terms in 1/n gives c as an explicit
  constant. Side bets, registered now so they can fail:
  (a) the limit is K = 4 exactly, i.e. Var(E) -> M, confidence 0.6;
  (b) the generic constant is c0 = 8 exactly, confidence 0.35, with 12 log 2 = 8.3178 the alternative at 0.2;
  (c) c as a function of h is c0 + sum over P | h of g(|P|) with g(4) ~ 1.0, g(8) ~ 0.9, g(16) ~ 0.5,
      confidence 0.5.
- **F6 (other fields).** If F3 passes over F2, the same machinery over F3 must give kappa_pred within 0.05
  of the sampled kappa_F3 (0.63 at n = 16, 0.80 at n = 18, both +- 0.1). Not reached = not run, not failed.

## Notes written before the run

The four-tuple sum needs relative precision of order n^2/q^n (about 2^-15 at n = 24) because the main terms
of (1/q^n) Q4 and sum_h S^2 cancel and only the truncation terms survive: long double at minimum, and the
degenerate pairs (k = 0, k = h) must be excluded exactly, since they are a 3% effect on the surviving part,
not a negligible one. The pair count with conditions a|h, b|k, c|(h+k) is exactly q^(2(n-2))/(|a||b||c|)
only while deg(ac) <= n-2 and deg(bc) <= n-2; the boundary is where the answer lives, so it must be derived,
not assumed.
