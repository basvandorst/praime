## 21. Gaps between Mersenne exponents (computed; the size law is the conjecture of Lenstra, Pomerance and Wagstaff; the remainder law is elementary)

The question: do the gaps between consecutive Mersenne exponents follow a rule, in their size or in their remainders, that random primes would not follow? The test is run on both pages: two layouts on [prime2.html](writeup/code/mersenne/prime2.html) and machine 24 on [prime3.html](writeup/code/mersenne/prime3.html).

**The data.** The 52 known exponents. GIMPS has checked every exponent below 83,200,483 twice (fact 6301 of [FACTS.md](FACTS.md)), so the first 51, up to 82,589,933, are certainly consecutive; for the gap from 82,589,933 to 136,279,841 that is not yet certain, and it is left out of every count. The 50 certain gaps: 1, 2, 2, 6, 4, 2, 12, 30, 28, 18, 20, 394, 86, 672, 924, 78, 936, 1,036, 170, 5,266, 252, 1,272, 8,724, 1,764, 1,508, 21,288, 41,746, 24,260, 21,546, 84,042, 540,748, 102,594, 398,354, 140,482, 1,577,952, 45,156, 3,951,216, 6,494,324, 7,529,094, 3,040,572, 1,928,368, 4,437,506, 2,180,200, 4,574,010, 5,487,134, 468,808, 14,772,552, 16,322,120, 3,025,636, 5,357,016. All but the first (2 → 3) are even.

**Sizes (computed against a conjecture).** The heuristic of Lenstra, Pomerance and Wagstaff says that log₂ of the exponents behaves like a random scatter (a Poisson process) with e^γ ≈ 1.781 points per doubling. Then log₂(p_(n+1)/p_n) is exponential with mean e^(−γ) = 0.5615. Tested with 20,000 runs of the model for each statistic ([mexp_gaps.py](writeup/code/mersenne/strategies/ten/expgaps/mexp_gaps.py) → [mexp_gaps.txt](writeup/code/mersenne/strategies/ten/expgaps/mexp_gaps.txt)):

| Exponents | Gaps | Mean log₂ ratio | p | Kolmogorov–Smirnov distance | p | Correlation of one ratio with the next | p |
|---|---|---|---|---|---|---|---|
| from 5 on | 48 | 0.500 | 0.45 | 0.102 | 0.66 | −0.10 | 0.46 |
| from 127 on | 39 | 0.495 | 0.46 | 0.154 | 0.29 | −0.08 | 0.61 |

The largest ratio is 2^2.04 (127 → 521), the smallest 2^0.0158 (9,689 → 9,941). Counted per doubling from 2^2 to 2^26 the exponents are 2, 1, 3, 1, 3, 0, 0, 2, 1, 3, 2, 3, 3, 1, 2, 2, 0, 2, 2, 2, 1, 1, 5, 4: mean 1.92, variance 1.56, so variance/mean 0.81; a Poisson count is this even or more in 28 % of runs. The sizes fit the model; a large jump is not followed by a small one more often than chance.

**Remainders (elementary, then computed).** m divides p_(n+1) − p_n exactly when the two exponents leave the same remainder mod m. For a random large prime the remainder mod m is spread evenly over the φ(m) remainders prime to m, so two independent ones agree with probability 1/φ(m). The values of m were fixed before the run: 3, 4, 5, 7, 8, 9, 11, 12, 13, 16, 24. Counted over the 42 gaps between the exponents from 61 on, against two models with 5,000 runs each. In model A every exponent is replaced by a random prime of about its size (window ×/÷ 1.5 below 10,000, ±5 % above). Model B uses only random primes for which 2^q − 1 has no factor 2kq + 1 with k ≤ 100, as a Mersenne exponent has none:

| m | Gaps that are multiples of m | 42/φ(m) | Model A | Model B | p (model B, two-sided) |
|---|---|---|---|---|---|
| 3 | 21 | 21.00 | 20.9 | 21.1 | 1.00 |
| 4 | 26 | 21.00 | 21.0 | 21.0 | 0.17 |
| 5 | 6 | 10.50 | 10.4 | 10.6 | 0.13 |
| 7 | 10 | 7.00 | 7.0 | 7.1 | 0.33 |
| 8 | 12 | 10.50 | 10.5 | 10.6 | 0.73 |
| 9 | 10 | 7.00 | 7.0 | 7.2 | 0.34 |
| 11 | 3 | 4.20 | 4.2 | 4.3 | 0.71 |
| 12 | 14 | 10.50 | 10.4 | 10.7 | 0.32 |
| 13 | 5 | 3.50 | 3.5 | 3.7 | 0.61 |
| 16 | 4 | 5.25 | 5.2 | 5.3 | 0.72 |
| 24 | 8 | 5.25 | 5.3 | 5.4 | 0.33 |

[mexp_gaps_check.py](writeup/code/mersenne/strategies/ten/expgaps/mexp_gaps_check.py) → [mexp_gaps_check.txt](writeup/code/mersenne/strategies/ten/expgaps/mexp_gaps_check.txt) recomputes the gaps, the sizes and every count with sympy and plain integers, and finds model A within 0.6 of 42/φ(m) for each m (0 differ). The smallest p is 0.13; with eleven values of m that is what chance gives. The largest deviation is for m = 4 and 5. For m = 4 the exponents are more often ≡ 1 (mod 4) than random primes (28 of 43 from 61 on; model B gives 51.4 %). This tilt is known: a factor 2p + 1 of 2^p − 1 is possible only for p ≡ 3 (mod 4), and trial division up to k = 100 captures only part of it.

**The gear version (machine 24 on prime3.html).** A tick is one gap; wheel m is home when m divides the gap. Over the wheels 2 to 60 and the same 42 gaps, 4 wheels are off at the 5 % level in model B: 15 (1 home, 5.4 expected), 21 (8 home, 3.6 expected), 30 (1 home, 5.4 expected), 42 (8 home, 3.6 expected). They are two pairs, m and 2m, so really two findings: few gaps are multiples of 15 and many are multiples of 21. A sequence drawn from model B itself gives 1.2 such wheels on average, and 4 or more in 8 % of runs. That is not unusual, and the wheels 15 and 21 were not chosen in advance.

**What the gaps cannot do.** If the model holds and no exponent below 142,351,031 is missing (every exponent below it has been tested once, fact 6301), the next exponent has median 186 million and lies below 349 million with 90 % chance (heuristic). The gaps give no sharper prediction, because they look like those of random primes chosen at the right rate.

**On the pages.**
- prime2.html, "Gaps between Mersenne exponents: one row per gap, on a doubling scale" (`expgaprows`). Each row runs from one exponent to the next, drawn with the primes in between, so the length of a row is log₂ of the ratio.
- prime2.html, "Gaps between Mersenne exponents: remainders mod P" (`expgapmod`). Only the exponents, one row each, in the column of their remainder mod P; with Links: In order, a vertical link is a gap that is a multiple of P. The note counts that over all 51 certain exponents for any P and gives the binomial p against 1/φ(P).
- Both layouts are in [lx.js](writeup/code/mersenne/strategies/ten/lx.js) (added by [edit32.py](writeup/code/mersenne/strategies/ten/expgaps/edit32.py)).
- On every layout of prime2.html the option Links: "In order, with the gaps as numbers" writes the gap on each link between consecutive exponents, and lists the gaps under the picture. The toggle "Highlight the exponents" dims everything else and rings the exponents. Both were added by [edit33.py](writeup/code/mersenne/strategies/ten/expgaps/edit33.py); the links are page code, so they need no check beyond the screenshots.
- Screenshots: [shots/eg_rows_1e6.jpg](writeup/code/mersenne/strategies/ten/expgaps/shots/eg_rows_1e6.jpg), [shots/eg_mod4.jpg](writeup/code/mersenne/strategies/ten/expgaps/shots/eg_mod4.jpg), [shots/eg_mod5.jpg](writeup/code/mersenne/strategies/ten/expgaps/shots/eg_mod5.jpg), [shots/eg_mod12.jpg](writeup/code/mersenne/strategies/ten/expgaps/shots/eg_mod12.jpg); with the gaps as numbers and the exponents highlighted: [shots/gp_rows_hi.jpg](writeup/code/mersenne/strategies/ten/expgaps/shots/gp_rows_hi.jpg), [shots/gp_mod4_hi.jpg](writeup/code/mersenne/strategies/ten/expgaps/shots/gp_mod4_hi.jpg), [shots/gp_spiral_hi.jpg](writeup/code/mersenne/strategies/ten/expgaps/shots/gp_spiral_hi.jpg), [shots/gp_sacks_hi.jpg](writeup/code/mersenne/strategies/ten/expgaps/shots/gp_sacks_hi.jpg), [shots/gp_plain_rows.jpg](writeup/code/mersenne/strategies/ten/expgaps/shots/gp_plain_rows.jpg).
- prime3.html, machine 24: the status line counts the multiples of 3, 4, 5 and 7 among the gaps so far. [page_check_24.txt](writeup/code/mersenne/strategies/ten/expgaps/page_check_24.txt) shows that at tick 50 it gives the counts of the table (21, 26, 6, 10).

What this is and is not: the size test repeats, with today's 51 exponents, a check that Wagstaff and others made with fewer. The remainder test is elementary. Neither finds anything beyond the model.

