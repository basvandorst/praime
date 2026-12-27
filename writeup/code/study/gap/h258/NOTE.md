# h258 — ideas 34 and 35 (27 Dec 2026, 12:36–13:10 UTC)

Directive: work idea 34 (soft edges at primorial multiples) briefly and exactly, then idea 35
(the sharp-cutoff theorem) as the real work. Sections 301 and 302 of GAP_25DEC.md.

## 1. Idea 34

Lemma 34 and its side condition $P\#_r > 2(p_{r+1}-1)$: see section 301. The condition is not
decoration — it is exactly what fails at $r = 2$, where $6-3 = 3$ and $6-4 = 2$ are prime.
Those are the only 2 failures in $7 \times 20 \times 2(p_{r+1}-2)$ = 2420 tested integers, and
both are the case $|kP\# + j| = q$.

Zone geometry (measured, `primorial.py`):

| $r$ | $p_r$ | $p_{r+1}$ | $P\#$ | $\ln P\#$ | radius | radius$/\ln P\#$ | $kP\#\pm1$ prime (of 40) |
|---|---|---|---|---|---|---|---|
| 2 | 3 | 5 | 6 | 1.792 | 4 | 2.232 | 28 |
| 3 | 5 | 7 | 30 | 3.401 | 6 | 1.764 | 27 |
| 4 | 7 | 11 | 210 | 5.347 | 10 | 1.870 | 23 |
| 5 | 11 | 13 | 2310 | 7.745 | 12 | 1.549 | 21 |
| 6 | 13 | 17 | 30030 | 10.310 | 16 | 1.552 | 22 |
| 7 | 17 | 19 | 510510 | 13.143 | 18 | 1.369 | 13 |
| 8 | 19 | 23 | 9699690 | 16.088 | 22 | 1.367 | 10 |

The last column is why the zone is two flanking intervals and not one: the centre three points
$kP\#-1, kP\#, kP\#+1$ are not covered by the lemma, and the outer two are frequently prime.

## 2. Idea 35

### 2.1 Where the sketch's first route dies

Idea 35 names Bernstein's inequality first and sign-counting in parentheses. Bernstein needs
$\sup_I|B|$; the hypothesis gives a bound on $B$ only off the $\Delta$-neighbourhoods of the
primes, which is where the overshoot of a band-limited approximation to a step lives. The
Remez-type conversion costs $\exp(cT\varepsilon|I|)$ with $T\varepsilon|I| \asymp X/\log X$.
Dead. The parenthesis is the theorem.

### 2.2 The proof's two deliberate choices

1. **Differences, not derivatives.** $G(u) = E(u+\delta)-E(u)-J/4$ keeps the bounded remainder
   $R$ admissible (an $A$ with a bounded non-smooth remainder has no usable derivative). This
   is why the tolerance is $\theta+\eta < J/20$ rather than $J/2$: the $R$-differences are
   subtracted twice.
2. **Arbitrary coefficients.** Nothing in the proof uses $c_\rho = 1/\rho$, so the theorem
   bounds every linear functional of the zeros of height $\le T$, which is the only version
   that is a barrier rather than a statement about one formula.

### 2.3 What is recalled and what it carries

- Zero-counting (Pólya–Langer / Cartwright): $\#$zeros $\le D-1+T|I|/\pi$. **Load-bearing.**
  Tested on 160 random exponential sums: 0 violations, tightest ratio 0.890 (`zerocount.py`).
- Riemann–von Mangoldt $N(T) \sim (T/2\pi)\ln T$: used only in Corollary (i) to turn the
  inequality into $T \gg N^*/\ln X$.
- Selberg sieve for small gaps: used only for the unconditional form of Corollary (iii); the
  measured gap fractions (`gaps.py`) stand on their own.
- Chebyshev $\theta(p_r)\sim p_r$: used only for "radius $\to \ln Y$".

Nothing in Theorem S itself depends on a recalled *cost* exponent.

### 2.4 Numbers

Gap supply (`gaps.py`), fraction of primes in $[X,2X]$ with gap exceeding $\ln X$:
0.4034 ($10^6$), 0.3793 ($10^7$), **0.3671 ($10^8$, held out)**, against $e^{-1} = 0.3679$.

Least resolving bandwidth (`steps.py`, exact minimax by LP): $T/N = 0.50$ ($N=6$), 0.75 (12),
0.75 (24), **0.771 (48, held out)**. The ratio is bounded away from zero — the point.

### 2.5 Status against the log

Section 5 measured $T \approx 1.5x$; Theorem S proves $T \gg x/\ln^2 x$. The theorem is weaker
by $\ln^2 x$ and I claim nothing more. It is new as a theorem (grep of `notes/` for
"sharp cut" and "rung D" finds only the measured refutation and the FQ/KNOTS uses of the phrase
in unrelated senses), and it is unconditional and coefficient-free, which the measurement is not.

## 3. Clauses

P1 failed (2/2420, the $r=2$ degeneracy, against idea 34's phrasing). P2–P5 held. P6 held on
both clauses. No clause failed in a direction that flatters either verdict.

## 4. Owed

- The $\ln^2X$ gap between Theorem S and the measured $T \approx 1.5x$.
- The Selberg-sieve step of Corollary (iii) is recalled; only the gap fractions are measured.
- Idea 34's Rankin-type stretch is recalled and not checked at all (no construction was run);
  the "no power saving" conclusion does not depend on which of the long-gap results is current.
