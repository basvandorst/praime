# Primes: what we found (Dutch: Priemgetallen: wat we ontdekten)

Page of 18 December 2026. Kind: report in plain language of the agent session of 16-18 December 2026 (57 agents, two at a time; every prediction sealed with a sha256 before the count). Cards per finding with example, pre-registered conjecture and confirmation; two bar charts of blind measurements; a grid of 1-600 with primes and twin pairs.

## What it shows

Thirteen findings tagged proved / blind-tested / known, a section on the "extra per quadruple" (the pair-correlation excess), a section on where that excess lives, a reading guide ("primes are counted, not drawn"), and lists of what failed and what is open.

## Claims and numbers (as the page states them)

Blind-tested, own results:
- Consecutive primes: the page's formula for the last digit of the next prime gives at $10^{19}$ 21.311 % same digit, counted 21.309 %; the published formula gives 21.565 %. Up to $10^6$: after a prime ending in 1 the next ends in 1 in 16 % and in 7 in 33 % of cases (Lemke Oliver and Soundararajan 2016 is cited as the discovery).
- Gaps: at $1.5 \cdot 10^{19}$ the correlation of two consecutive gaps is predicted $-0.012200$, counted $-0.012233$; equal consecutive gaps predicted 1.2820 %, counted 1.2824 %; eight sealed rules, all passed.
- Variance model of the Hardy-Littlewood pair counts: polynomial world predicted 2.70152, measured 2.70307. Twins to $10^6$: predicted about 8250, counted 8169; to $10^7$: about 58750 vs 58980.
- The excess in $\mathbb{F}_2[t]$ is exactly 3 per quadruple and equals a sum over the six pairs, $6 \cdot \tfrac12$; for $q$ coefficients $6q/(q-1)$; blind test at degrees 20-24 off by at most 0.18 (allowed 0.22); for odd $q$ the true value falls below the sum (76 % at $q = 3$), unexplained.
- Integers: the excess is not a constant. By $x$: 3.26 (around $10^5$), 3.00, 2.75, 2.67, 2.71 (around $2 \cdot 10^8$), each $\pm 0.06$; by distance class at $x \approx 2 \cdot 10^8$: 3.40, 3.10, 2.49, 1.90. Decomposition: a part 3.57 from zeta zeros is understood; minus a part growing with $x$, about 1.4 % (1.0-1.4 %) of the random term; 2.7 % in $\mathbb{F}_3[t]$. Control on artificial primes obeying Hardy-Littlewood exactly: $-0.008 \pm 0.035$ %.
- The deficit sits only at the start of the number line (X36): window $[1, 262144]$ gives 1.20 %, the window two lengths further gives $0.10 \pm 0.09$ %. Relative deficit by shift: 1.14 (1/8 length), 1.07 (1/4), 0.74 (1/2), 0.77 (1), $-0.09$ (2), then about 0 out to 1024 lengths. Far from 0 Hardy-Littlewood holds to 0.1 %.
- Short windows: windows of 100 below $10^7$ hold 6.2 primes on average with variance 3.9 (random: 6.2); Montgomery-Soundararajan constant 2.4151, measured 2.4078 in six new windows to $10^{12}$ (theory known).
- Möbius (Chowla): at $2^{28}$ the same statistic is within 0.00012 of 1, so no excess.
- The Möbius "coin" on integers without divisors below $x^{0.34}$ to $x^{0.48}$ gave an excess of 45-67 %, read as products sharing a prime factor; at distances where that cannot happen the value goes from 1.14 to 0.97, crossing 1 near $x^{0.40}$.

Proved (checked by a second agent):
- Parity law for the number of irreducible factors of $F(L)$ over $\mathbb{F}_q$, even $q$, $L' = A^2$; 6440 cases factored, 0 errors. Corollary: irreducible twice as often in the "odd" half. The sign $\chi(b_0)$: Jacobi symbol $(q/d)$ for odd $d$, a formula in the two top coefficients for even $d$; 312 cases checked.
- Law R: closed form for the Möbius sign of $h^4 + c$ in $\mathbb{F}_q[t]$ (special case of Conrad-Conrad-Gross).
- Twist polygon: a lower bound for the Newton polygon, 6,478,237 of 6,478,237 cases on or above it; a case of a known inequality.
- Super-repulsion of zeros at $q = 2$: about 75 close pairs where random matrices predict 100; explained by the Hardy-Littlewood series (known for number fields).

## Insights stated

Primes are counted, not drawn: fixed totals make short windows calmer than random and give each pair a small excess; the sieve distributes the places (Hardy-Littlewood, last-digit bias); what remains is one coin (Möbius) without excess. The page calls this a reading guide, not a theorem, and notes it failed twice where it predicted something new.

## Failed and open (page's list, abridged)

Two guessed counting formulas; the $1/q$ failure rate at the twist polygon (0 found, 120 expected at $q = 19$); two derivations of the excess (3.31, 3.37) wrong; predicted decline $-0.168$ per step, measured $-0.071$; the constant 3/8 for triples already proved (De la Bretèche 2024); a character bug mod 7 and 16 fixed and all numbers recomputed. Open: why the deficit lives only near 0 and fades between 1/2 and 2 window lengths; the random control in a shifted window; whether the coin crosses 1 at $x^{0.4027}$; novelty of the consecutive-prime formula (Tao blog comment 2017, Lichtblau 2019 unread) and of the parity law (Kim-Koepf 2010).

## Relation to the repo

`EXPERIMENTS.md` (X-numbered experiments of 10-18 December), `writeup/code/study/prereg/`, FINDINGS on the origin deficit (loop of 20 December continues X36).
