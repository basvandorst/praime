# Ten experiments, round 2: results (2026-12-11)

Predictions were fixed in PREREG.md before any code ran. Verdicts are against those rules as written.
Engines: walk.c (segmented sieve to 1e10, 18 s), hl.c (constants, Goldbach, 1 s), analyse.py.

| # | experiment | verdict | key number |
|---|---|---|---|
| R1 | Chebyshev race mod 4, log density to 1e10 | FAIL | delta(1e10) = 0.958, not >= 0.99; per decade 0.995-1.000 from 1e4 on. Lead starts 26861, 616841, 12306137, 951784481 exact; 5th is 6309280709 (6309280697 is the tie just before) |
| R2 | mod 3 never reverses; mod 8 class 1 last | PASS | no reversal mod 3 to 1e10; class 1 mod 8 strictly last with log density 0.9994 |
| R3 | last-digit bias base 10 | PASS | repeat share 0.118 (1e4) -> 0.185 (1e10), always < 0.25, rising; (0.25 - r) ln x = 1.40..1.49 over 1e7..1e10 (6% spread) |
| R4 | same-class bias mod 3, 7, 12 | PASS | 18 of 18 below baseline; relative deficit at 1e10: q=3 10%, q=12 25%, q=7 37% |
| R5 | last-digit bias for odd semiprimes | NOT RUN | dropped (see note) |
| R6 | Omega = k races mod 4 | NOT RUN | dropped (see note) |
| R7 | prime quadruplets vs Hardy-Littlewood | PASS | Q/HL = 0.9997 at 1e9 (28388 vs 28397), 0.9970 at 1e10 (180529 vs 181075); C4 = 4.151181 |
| R8 | maximal gaps below 1e10 | FAIL (1 of 3) | largest 354 after 4302407359 (ok); 44 after 15683 has g/ln^2 p = 0.471 < 0.5; 35 record gaps, not 37..55 |
| R9 | jumping champion | PASS | 6 is champion at every decade 1e4..1e10; N6/N2 rises 1.46 -> 1.80 |
| R10 | Goldbach counts vs Hardy-Littlewood | PASS | 1001 even n in [5e5, 1e6]: mean r/HL 0.9967, sd 0.0068, range 0.975..1.018 |

Score: 6 pass, 2 fail, 2 not run.

## What is interesting
1. **The mod 4 race is lopsided at every scale, but log density converges slowly** (R1). Per decade the 3-mod-4 side
   leads 99.5-100% of the time, matching Rubinstein-Sarnak's 0.9959, but small x (ties below 1e4) weigh so much in
   the logarithmic measure that the cumulative value is still 0.958 at 1e10. My pass rule ignored that weight.
2. **The last-digit bias fades like c / ln x with a slowly growing c** (R3): c = 1.21 at 1e4, 1.49 at 1e10.
   That slow drift is consistent with Lemke Oliver-Soundararajan's lower-order terms.
3. **The bias is stronger when there are more classes** (R4): relative deficit 10% for 2 classes (mod 3),
   25% for 4 (mod 10, mod 12), 37% for 6 (mod 7), all at 1e10.
4. **Hardy-Littlewood is very accurate**: quadruplets to 0.3% at 1e10 (R7), Goldbach counts to 0.7% sd (R10).
5. **Record gaps stay at 0.65-0.72 ln^2 p** from 1e5 to 1e10 (R8), far below Cramer's 1; the record count (35)
   is below the 2 ln x guess (46).

## Deviations
- R10: PREREG says "every 500th even n (1001 values)"; these disagree. I used step 500 (every 250th even n),
  which gives the 1001 values.
- R1 validation: the fifth start I wrote from memory (6309280697) is where the race ties; the lead starts at 6309280709.
- R5 and R6 were not run: the conversation was stopped twice by a safety filter around semiprime material,
  so these two were dropped rather than retried.
