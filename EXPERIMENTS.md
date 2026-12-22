# Pre-registered prime experiments, 10–18 December 2026

> **In short:** Five pre-registered rounds (10–16 Dec) and five night blocks (16–18 Dec) tested laws for primes over $\mathbb{Z}$ and over $\mathbb{F}_q[t]$. Every prediction was written, and from round 5 on hashed with sha256, before its test data existed. Over $\mathbb{F}_2[t]$ the Hardy–Littlewood twin error $E(h)$ has variance $\kappa \cdot I^2/2^n$; the four-point series gives $\kappa = 4 - (20 + 16\Sigma)/n + O(1/n^2)$ with $\Sigma = 1.2290890$; the total error over all shifts is exactly $q/(q-1) \cdot \mathrm{base}$; $\kappa(28)$ was predicted blind to 0.0016. An all-orders truncated-sieve evaluation of the consecutive-prime residue bias matched blind counts at $10^{18}$–$10^{19}$ to sampling noise. A characteristic-2 parity law for $\lambda(F(L))$ was proved and refereed. Over $\mathbb{Z}$ the per-tuple excess is not 3 ($c = 2.66 \pm 0.07$, falling with $x$), and a 1.0–1.4 % energy deficit exists only in windows near the origin. On 20 December a deterministic toy, the $z$-rough numbers pinned at 0, was found to have the same deficit (1.2–2 % of $D$ at $u = \ln x/\ln z \approx 2.7$, three normalisations, $2^{16}$–$2^{23}$); it is a property of a window that starts at a symmetry point of the sieve, and about half of it is the interference of mirror pair frequencies, a positive-definite cosine series in the window centre (section 15).

**Status:** mixed; each item carries its own label. Labels for the night blocks: proved (second agent checked) / proved modulo ⟨theorem⟩ / blind-tested (pre-registered, passed) / computed (not blind) / heuristic / known in literature / failed / open. Hardy–Littlewood (HL) and Bateman–Horn are conjectures; every "prediction" from them assumes them. All sources are in [writeup/code/study/prereg/](writeup/code/study/prereg/) (many in Dutch; translated here). Numbers are copied from those files, not recomputed.

**Notation.** Over $\mathbb{F}_q[t]$: $I = I(n)$ = number of monic irreducibles of degree $n$; $A(n,h) = \#\{f \text{ irreducible of degree } n : f + h \text{ irreducible}\}$ (ordered); $S(h)$ = singular series; $\mathrm{base} = I^2/q^n$; $E(h) = A(n,h) - S(h) \cdot \mathrm{base}$; $\kappa = \sum_h E^2/(\mathrm{nadm} \cdot \mathrm{base})$, $\mathrm{nadm}$ = number of admissible shifts. Over $\mathbb{Z}$: $f = \Lambda$ on odd $n \le x$, $R(h) = \sum f(n)f(n+h)$, $E(h) = R(h) - S(h)(x - h)$, $D = \sum_h \sum_n f(n)^2 f(n+h)^2$ (diagonal), $\kappa_Z = \sum_h E^2/D$.

## 1. Method

- Each round has a PREREG file: quantity, prediction, pass rule, written before any code of that round ran. Files are never edited; corrections are appended as dated paragraphs.
- From round 5: each registration (and, later, the frozen verdict script) is hashed with sha256 and made read-only. The main session compared file times: registration before the first test-data file, in every block.
- Blind = test heights, degrees or moduli not computed at registration time. Where data existed or were seen, the sources say "semi-blind" or "not blind"; this file keeps that wording.
- Verdicts are applied as registered. A FAIL stays a FAIL, also when its cause is later found to be a bug.
- Night blocks: at most 2 agents at a time; proofs and headline claims went to a separate referee agent with its own code.
- Machine: 2 cores, 3.8 GB. Jobs ran with nice and ulimit -v 0.5–1.5 GB, one heavy process per agent.

## 2. Round 1 (10 Dec): ten experiments

Sources: [PREREG.md](writeup/code/study/prereg/PREREG.md), [RESULTS.md](writeup/code/study/prereg/RESULTS.md). Score 6 pass, 4 fail.

| id | measured | prediction / rule | verdict | key number |
|---|---|---|---|---|
| E1 | $\mathbb{F}_2[t]$ twin irreducibles, shift $t^2+t$, $n = 8..29$ | $A \sim S(h)2^n/n^2$, ratio in $[0.9, 1.1]$ for $n = 16..26$ | PASS | ratio 1.0000, 1.0022, 0.9992, 1.0003 at $n = 26..29$; same for 7 shifts |
| E2 | $\mathbb{F}_q$ twins, shift 1, $q = 3..23$, $n = 4, 5$ | $\vert \mathrm{ratio} - 1\vert \cdot \sqrt{q} \le 2$ for $q \ge 7$; $S$ beats $S = 1$ in most cases | PASS | $\le 0.24$ for $q \ge 7$; $S$ better in 14/16 |
| E3 | Var of $\Lambda$-weighted counts in $\mathbb{F}_q[t]$ short intervals | $\mathrm{Var} = q^{h+1}(n - h - 2)$, ratio in $[0.8, 1.2]$ ($q = 5, 7$) | PASS | 0.94..1.05; $q = 2$: 0.93..1.00; Poisson off 10–80 % |
| E4 | primes of $n^2 + n + A$, $n < 2 \cdot 10^5$, from the class number | Bateman–Horn with $C$ from $h(d)$, all 60 within 3 % | PASS | all 60 within 3 %, max $\vert z\vert$ 1.73, $\mathrm{sd}(z)$ 0.64 |
| E5 | least split prime $n^+(d)$, $\vert d\vert \le 4 \cdot 10^6$ | Heegner $d$ hold the records; $n^+/\ln^2\vert d\vert < 1$; median ratio $\ge 5$ | FAIL (2 of 3) | median 10.3× higher; max $n^+/\ln^2\vert d\vert = 0.49$; $d = -232$ ($h = 2$) ranks 4th |
| E6 | Beurling primes: $p \to p \cdot e^{\delta u}$ | error of $N(x) \sim x^\theta$, $\theta$ in $[0.4, 0.6]$ | PASS | $\theta = 0.46$–$0.53$, all $\delta$; real primes $\theta \approx 0$ |
| E7 | Liouville correlations to $10^9$ | $\vert S_1\vert$, $\vert S_2\vert$, $\vert T\vert \le 5\sqrt{N}$; $L(N) > 0$ first at 906,150,257 | PASS | max $\vert S\vert/\sqrt{N}$ 1.94; Tanaka's value reproduced |
| E8 | Dummit–Granville–Kisilevsky semiprime bias | $D/N$ formula within 5 % | FAIL | formula missed a factor 2; $D$ itself to 6 % at $10^9$; corrected ratio 7–18 % off |
| E9 | Sathe–Selberg $\pi_k(10^8)$ | within 10 % for $k = 1..7$ | FAIL | only $k = 1$; −15..−21 % at $k = 2..4$, +23 % at $k = 5$ |
| E10 | Linnik: max least prime in progressions | max $P(q)/(\varphi(q) \ln^2 q) < 1$; mean ratio $1 \pm 0.3$ | FAIL (1 of 2) | mean 0.978 (pass); max 2.16 at $q = 461$ |

**What is new**
1. HL for twin irreducibles holds over $\mathbb{F}_2$ at fixed $q = 2$ (an open case; Sawin–Shusterman need large $q$) to 0.1–0.3 % at $n = 26$–$29$, for 7 shifts. Over $\mathbb{F}_3$ even degrees start with a deficit ($n = 4$: no twins, checked by brute force) that is gone by $n \approx 12$.
2. The short-interval variance $q^{h+1}(n - h - 2)$ (Keating–Rudnick theorem for $q \to \infty$; not the Cramér value $q^{h+1} \cdot n$) is visible already at $q = 2$.
3. Prime-rich quadratics follow from $h(d)$: $L(1, \chi_d) = \pi h(d)/\sqrt{|d|}$, $C = k_d/L(1, \chi_d)$, prime count to 0.1–0.5 %. 193 discriminants with $|d| \le 4 \cdot 10^6$ have $L(1, \chi_d) < L(1, \chi_{-163}) = 0.2461$. $n^2 + n + 247757$ ($d = -991027$, $h = 63$, $L = 0.199$) gives 74,412 primes for $n < 2 \cdot 10^5$, against 59,809 for $n^2 + n + 41$ (+24 %).
4. Jittering primes turns the error of the generalised-integer count from $O(1)$ into about $\sqrt{\delta x}$: exact integrality is what makes $N(x)$ rigid.
5. Sub-Poisson behaviour: E4 $z$-scores have sd 0.64; E10 least primes cover residue classes faster than a coupon collector (0.59–0.68 against about 0.93; exploratory, unverified).

**Deviations and errors.** E1 first showed a stable +3.8 % excess: floating-point cancellation in $(1 - 2/Q)/(1 - 1/Q)^2$ for $Q \approx 2^{53}$; it vanished with log1p sums. E8 (algebra) and E10 (constant) are prediction errors.

## 3. Round 2 (11 Dec): races, last digits, clusters, Goldbach

Sources: [ronde2/PREREG.md](writeup/code/study/prereg/ronde2/PREREG.md), [ronde2/RESULTS.md](writeup/code/study/prereg/ronde2/RESULTS.md). Score 6 pass, 2 fail, 2 not run.

| id | measured | prediction / rule | verdict | key number |
|---|---|---|---|---|
| R1 | log density of $\pi(t;4,3) > \pi(t;4,1)$ to $10^{10}$ | $\delta$ in $[0.99, 1.00]$ (Rubinstein–Sarnak 0.9959); lead starts as Bays–Hudson | FAIL | $\delta(10^{10}) = 0.958$; per decade 0.995–1.000; 5th start 6309280709, not 6309280697 (a tie) |
| R2 | races mod 3 and mod 8 | no reversal mod 3 below $10^{10}$; class 1 mod 8 last, density $\ge 0.95$ | PASS | density 0.9994 |
| R3 | same last digit of consecutive primes | $r < 0.25$, rising; $(0.25 - r)\ln x$ constant ± 15 % on $10^7..10^{10}$ | PASS | $r = 0.118$ ($10^4$) → 0.185 ($10^{10}$); $(0.25 - r)\ln x = 1.40..1.49$ |
| R4 | same class mod 3, 7, 12 | below $\sum f_a^2$ at every decade, 18 checks | PASS | 18/18; relative deficit at $10^{10}$: $q = 3$ 10 %, $q = 12$ 25 %, $q = 7$ 37 % |
| R5 | last-digit bias of semiprimes | — | NOT RUN | dropped |
| R6 | $\Omega = k$ races mod 4 | — | NOT RUN | dropped |
| R7 | quadruplets $(p, p+2, p+6, p+8)$ | Q/HL in $[0.97, 1.03]$ at $10^9$, $10^{10}$ | PASS | 0.9997 (28388 vs 28397), 0.9970 (180529 vs 181075); $C_4 = 4.151181$ |
| R8 | maximal gaps below $10^{10}$ | 354 after 4302407359; $g/\ln^2 p$ in $[0.5, 0.85]$; record count 46 ± 20 % | FAIL (1 of 3) | 354 correct; 44 after 15683 has 0.471; 35 records |
| R9 | jumping champion | 6 at every decade $10^4..10^{10}$; $N_6/N_2$ rising | PASS | $N_6/N_2$ 1.46 → 1.80 |
| R10 | Goldbach $r(n)$, 1001 even $n$ in $[5 \cdot 10^5, 10^6]$ | mean $r/\mathrm{HL}$ in $[0.97, 1.03]$, sd < 0.05 | PASS | mean 0.9967, sd 0.0068, range 0.975..1.018 |

**What is new**
1. The mod-4 race leads 99.5–100 % per decade, but the cumulative logarithmic density is 0.958 at $10^{10}$: small $x$ weigh heavily in the log measure.
2. Last-digit deficit: $0.25 - r(x) \approx c/\ln x$ with $c$ rising slowly, 1.21 at $10^4$ to 1.49 at $10^{10}$ (consistent with Lemke Oliver–Soundararajan's lower-order terms).
3. The relative repeat deficit grows with the number of classes: 10 % (2 classes), 25 % (4), 37 % (6) at $10^{10}$.
4. Record gaps stay at 0.65–0.72 $\ln^2 p$ from $10^5$ to $10^{10}$.

**Deviations and errors.** R10 used step 500 (every 250th even $n$) to get the stated 1001 values. R1's fifth start was written from memory. R5 and R6 were dropped after the session was stopped twice by a safety filter around semiprime material.

## 4. Round 3 (11 Dec): registered, no result file

[ronde3/PREREG.md](writeup/code/study/prereg/ronde3/PREREG.md) registers S1 (variance/mean of counts in short windows near $10^{10}$ against Montgomery–Soundararajan $1 - (\ln h - B)/\ln x$, $B = -1.4151$), S2 (triples with the same last digit below the Markov value $M_3 = \sum_a P(a,a)^2/P(a)$) and S3 (symmetry and repulsion of consecutive gaps). No results file exists in the sources. The short-interval variance was tested later (block 5, X31 cycle 2).

## 5. Round 4 (15–16 Dec): the error term of Hardy–Littlewood over F2

Sources: [ronde4/PREREG.md](writeup/code/study/prereg/ronde4/PREREG.md) (experiments B, C, C6, F), [ronde4/RESULTS.md](writeup/code/study/prereg/ronde4/RESULTS.md) (sections 1–13), Q4_BRUTE.md, Q4_DP.md, Q4_POINT.md. Grid: $n = 16..32$, all 1023 admissible shifts of degree $\le 11$.

| id | measured | prediction / rule | verdict | key number |
|---|---|---|---|---|
| B0 | validation vs round 1 | exact reproduction; inadmissible shifts give 0 | PASS | exact for $n = 16..29$ |
| B1 | exponent of $\vert A - M\vert$ | $\theta = 0.5 \pm 0.05$; max $\vert Z\vert \le 20$ | PASS | $\theta = 0.5139$, $c = 1.28$; max $\vert Z\vert = 7.50$ |
| B2 | dispersion of $z$ over shifts | $\mathrm{sd}(z) = \sqrt{2}$ (ordered-pair doubling) | FAIL | $\mathrm{sd}(z) = 0.713$ ($n = 16$) → 0.866 ($n = 32$) |
| B3 | shift dependence only through $S(h)$ | $\vert\mathrm{corr}\vert \le 0.15$ (6 correlations) | PASS | all $\le 0.074$ |
| B4 | no secondary term | mean $z$ within $\pm 2\,\mathrm{sd}/\sqrt{1023}$ for $\ge 11$ of 15 $n$ | PASS | 15 of 17 |
| B5 | Gaussian shape | $\vert\mathrm{skew}\vert \le 0.3$, $\vert\text{excess kurt}\vert \le 0.5$ at $n = 28, 30$ | FAIL (3 of 4) | $n = 30$: kurt 0.579 |
| C1 | Parseval of the Walsh spectrum | exact | PASS | relative error 0 |
| C2 | 4th moment of spectrum | $\kappa = 3.00 \pm 0.15$, no trend | FAIL | 3.83, 12.1, 31.1, 89.8, 276.1 at $n = 14..24$ |
| C3 | spectral identity for $\mathrm{Var}(E)$ | within 15 % | FAIL | 4.01, 4.09 $\times\,\mathrm{base}$ vs measured 2.3–3.0 |
| C4 | peaks = sieve, amplitude $\prod 1/(\vert P\vert - 1)$ | set equality and amplitude within 5 % | PART | amplitude law to 0.4 %; set equality fails |
| C5 | same law over $\mathbb{F}_3$ | $\mathrm{sd}(z) = \sqrt{3/S_3}$ within 10 % | FAIL | sampled $\kappa_{\mathbb{F}_3} = 0.32..0.80$ (later superseded, round 5 G) |
| C6a–c | fold of the spectrum over the shift subspace | exact; mean = peaks; error = sieve tail (H1) or background (H2) | PASS, PASS, H2 | removing background: $\mathrm{Var}(E)/\mathrm{base}$ 2.748 → 1.253; $\mathrm{corr}(\mathrm{background}, E) = +0.76$ |
| D | total error over all shifts (not registered) | — | law | total error $= q/(q-1) \cdot \mathrm{base}$, $q = 2, 3, 5, 7, 11$ |
| F1, F2 | $Q_4$ by DP vs brute force; four-point identity | 8 digits; exact integers | PASS | 17 digits; e.g. $12540 = 1740 + 10800$ ($n = 8$) |
| F3 | $\kappa_{\mathrm{pred}}$ from four-tuple HL | $\vert\kappa_{\mathrm{pred}} - \kappa\vert \le 0.05$, $n = 14..24$ | FAIL | −0.76, −1.12, −0.76, −0.64 at $n = 12..18$ |
| F4 | pointwise four-point errors | max $\vert Z_4\vert \le 40$, rms $\le 12$ | FAIL | 66.7, 67.5; rms 20.0, 17.6 (exponents confirmed) |
| F5 | $\kappa_\infty = 4$ (a); $c_0 = 8$ (b); $c$ local in $h$ (c) | side bets | (a) confirmed and derived; (b) FAIL; (c) unresolved | — |

**What is new** (labels from the source; "computed" = exact arithmetic, no fit)
1. *Admissibility is forced.* An irreducible $f$ of degree $\ge 2$ over $\mathbb{F}_2$ has $f(0) = f(1) = 1$, so twins need $t(t+1) \mid h$; every other shift gives exactly 0.
2. *The error law (computed).* $A(n,h) = S(h) \cdot I^2/2^n + E$, $\mathrm{mean}_h E = 0$, $\mathrm{Var}_h E = \kappa \cdot I^2/2^n$, square-root size ($\theta = 0.514$), all shift dependence carried by $S(h)$.
3. *Walsh spectrum (exact identity).* $A(n,h) - I^2/2^n = 2^{-n} \sum_a \hat{u}(a)^2(-1)^{a \cdot h}$, $\hat{u}$ the Walsh transform of the irreducibility indicator. Peaks sit at the sieve frequencies with $|\hat{u}(a)|/I = \prod_{P \in a} 1/(|P| - 1)$ (1.000000, 0.333352, 0.142879 at $n = 24$). There is no Bragg/diffuse split; the 4th moment diverges. The error term is the background (C6c, H2).
4. *Sum rule (found, not registered; source: "essentially a theorem ... may well be known or folklore; the verification over five fields is ours").*
   $\sum_{\deg h < n} S(h) = q^n - q^n/I(n) - q/(q-1) + O(q^{n/2})$, and
   $$\sum_{\deg h < n} [A(n,h) - S(h) I^2/q^n] = (q/(q-1)) \cdot I^2/q^n + O(q^{n/2}).$$
   The full divisor-sum product $\prod_P (1 - 2/|P|)(1 - 1/|P|)^{-2}(1 + 1/(|P|(|P| - 2)))$ is identically 1; the deficit is two truncations ($h = 0$ costs $\approx n$, the degree cut costs $q/(q-1)$). Measured total error/base at $q = 2$: 1.9373 ($n = 16$) → 1.9970 ($n = 26$). Function-field counterpart of Montgomery–Soundararajan $\sum_{h \le H} S(h) = H - \tfrac{1}{2}\log H - \tfrac{1}{2}(\gamma + \log 2\pi)$.
5. *Poisson law (computed, exact $\kappa$ from two Walsh transforms).* $\mathrm{Var}(E) = S(h) \cdot I^2/q^n \cdot (1 - c/n)$. $\kappa = 1.927$ ($n = 16$) … 2.637 ($n = 26$); $\lambda = \kappa/4 = \mathrm{Var}(E)/M$.
6. $\kappa$ *from the four-point series.* $\kappa = 8 + 4 \cdot \mathrm{base} \cdot D(n)$, $D(n) = Q_4(n)/q^{2n} - \sum_h S(h)^2/q^n$. The local averages of $S_4$ and of $S^2$ are the same polynomial, $(1 - 4u + 6u^2 - 3u^3)/(1 - u)^4$, $u = 1/|P|$; so the Euler products agree and $\kappa - 8$ is a pure truncation effect. $Q_4/q^{2n} \to 4.177120$.
7. *Closed forms (derived; checked against exact data).* Master identity from $\zeta$ of $\mathbb{F}_2[t]$: $\sum_{d\ge1}[\sum_{k\ge1} I(d) 2^{-dk}/k - 1/d] = 0$. Consequences: $C_3 \cdot \hat{C} = 1/16$ and $S_0^2 Y(1) = 1$ exactly. With $\Sigma = \sum_{N\ge2} \varphi(N)/(2^N - 2) = 1.2290890286918814$:
   $$\kappa_\infty = 4, \quad \kappa(n) = 4 - (20 + 16\Sigma)/n + O(1/n^2), \quad c = 20 + 16\Sigma = 39.6654244591, \quad \mathrm{Var}(E)/M = 1 - (5 + 4\Sigma)/n, \quad 5 + 4\Sigma = 9.9163561148.$$
   Also $b = 1.2493380881$ (not $5/4$); $\Psi(z) = \kappa_0 X(z)$ with $\kappa_0 = 1.1117308252433988$; constant term $C = 16.648252642475075$; divisor part of the $1/n^2$ coefficient $d_{2,D} = -8 - 16(1 + \Sigma)^2 - 4\Lambda_2 = -37.8551722217$ ($\Lambda_2 = -12.411558535922968$), confirmed to five digits.
8. *Four-tuple HL at fixed $q = 2$ ($\mathbb{F}_3$ failed).* $\sum_{(h,k)} N_4$ exceeds $\mathrm{base}^4 \cdot Q_4$ by a relative $12.2/q^n$, 22σ from zero; in $\kappa$ this is $\approx +205/n^2$ ($O(1/n^2)$, not $O(1/n)$).
9. *The $1/n^2$ coefficient of $\kappa$ (about +105) splits into three pieces:* divisor sums −37.855 (derived), $S$-weighted sum rule $-8\kappa_{\mathrm{sr}} \cdot M = -66.8$ (reduced to the variance of irreducibles in progressions at $q = 2$; later found to oscillate, ±10), four-point conjecture's own error +210 (the $\mathbb{F}_3$ failure).

**Deviations and errors.** B2, C2/C3 and C5 are prediction errors (wrong doubling argument; a two-component spectrum that does not exist; a constant carried over). Section 10's conclusion "$c$ cannot be derived from the four-tuple conjecture" was wrong and corrected in 10b. Section 11's $b = 5/4$ (a slipped numerator in Q4_DP.md) was superseded by section 12. Section 13's precision claims for $\kappa_{\mathrm{sr}}$ at $n = 27$ (0.34, ±0.1) were arithmetic slips (true $3.4 \cdot 10^{-4}$). Sections 5 and 7 ($\mathbb{F}_3$: $\kappa \approx 0.63$, limit 0.67, "ratio = square of the doubling") are superseded by round 5 G. The one-parameter $c_0 = 8$ was a $1/n^2$ artefact ($+118/n^2$).

## 6. Round 5 (16 Dec): $c(q)$, progressions, zeros, Galois orbits

Sources: [ronde5/PREREG.md](writeup/code/study/prereg/ronde5/PREREG.md), g_cq/REPORT.md, h_kr/PREDICTIONS.md, i_integers/PREDICTIONS.md, j_signs/PREDICTIONS.md, k_zeros/REPORT.md, n_galois/REPORT.md, hd/PREREG.md, hd/RESULTS.md.

| id | measured | prediction / rule | verdict | key number |
|---|---|---|---|---|
| G1–G2 | $\kappa_\infty(q)$, $c(q)$ for odd $q$; $q = 2$ specialisation | closed forms; $q = 2$ gives 4 and $20 + 16\Sigma$ | derived; PASS | $\kappa_\infty = 1/2$, $c(3) = 2.896597974081$ |
| G3 | $\kappa_{\mathbb{F}_3}(n)$, full shift family, $n = 6..16$ | $\vert n(\kappa - \tfrac{1}{2}) + c(3)\vert \le 150/n$ | PASS (bar too loose) | +0.151, −0.210, +0.064 at $n = 14..16$; within ±0.22 for $n \ge 9$ |
| G4 | $c(q)$, $q \to \infty$ | reported | — | $c(q) = 3/2 + 2/q + 4/q^2 + \dots$ |
| H1 | $\kappa_{\mathrm{sr}}(n)$ with 16-digit $S_0$ | re-measure | done | no limit: $2 + F(n)$, $F$ almost periodic (rms 0.14 on $n = 14..27$) |
| H2–H4 | $V(d)$ per modulus vs diagonal (zero-count) prediction | identity to $10^{-10}$; $\rho_{\mathrm{agg}}$ within 10 % | no verdict file | registered limit $\kappa_{\mathrm{sr}}^{\mathrm{diag}}(\infty) = 1.9528580748$ |
| I | $\lambda_Z = \sum E^2/\sum M$ for integer twin-type pairs | increase over factor 100, in $[0.4, 1.1]$ | no verdict file | registered: predicted FAIL; $\lambda_Z \to 1/2$, $\lambda_{\mathrm{HL}} = 0.23$ ($10^9$) |
| J | correlations of $E(h)$, $E(h')$ | within 3 SE of four-point prediction | no verdict file | raw tables in j_signs/tables_final.txt |
| K1 | zeros of $L(u,\chi)$, deg $d \le 12$, against measured $V(d)$ | identity to $10^{-8}$; Weil | PASS; strict FAIL for 192 unit-circle zeros | worst $4.4 \cdot 10^{-13}$; 42,072,288 zeros at $\sqrt{2}$ to $3.7 \cdot 10^{-10}$ |
| K2 | retrodiction of $\kappa_{\mathrm{sr}}$, $n = 14..27$ | $\le 0.02$ | PASS | max 0.0032 |
| K3 | out of sample $n = 28$ | $\le 0.02$ | PASS | 1.95840 predicted, 1.95735 measured |
| K4 | long run $n = 28..120$ | no limit; mean in $[1.97, 2.03]$ | PASS | mean 2.0038, rms 0.243 |
| N1 | rational zero pairs | $\ge 100\times$ chance; empty error band | PASS; band FAIL | 12,986 exact pairs ($\approx 11$ by chance) |
| N2 | Galois closure | 100 % | PASS | 0 failures in 15,213,272 checks |
| N3 | exactly periodic share of var F | $\ge$ 10 % | PASS | 19 %, period 630 |
| N5 | denominators divide $2 \cdot \exp(G_d)$ | all | FAIL | 768 exceptions in 46 moduli |
| N6 | golden law, exact | all 24 faithful characters | PASS | $a^2 = (2 + \zeta_5^e + \zeta_5^{-e}) \cdot b$ in $\mathbb{Z}[\zeta_{15}]$ |
| N7 | golden law on irreducibles | within 5 % | FAIL at $n = 16, 18, 20$ | Möbius term $2^{-n/4}$ = 6 % at $n = 16$ |
| HD1 | no rational pair at degree 13 | 0 pairs | literal FAIL; pass after quad precision (not registered) | 6 hits, one coincidence on 6 primes |
| HD2–HD4 | pairs only for lifts; denominators; $\ge$ 10 % of lifts | — | PASS; literal FAIL; FAIL | lift share 0.004 / 0 / 0.095 % at degree 14 / 15 / 16 |

**What is new**
1. $c(q)$ *in closed form (derived, measured at $q = 3$).* Odd $q$: $\kappa_\infty(q) = 1/2$, $c(q) = 3/2 + 1/(q - 1) + \sigma(q)$, $\sigma(q) = \sum_{N\ge2} \varphi(N)/(q^{N-1} - 1)$. Unified: $c/\kappa_\infty = 3 + 2/(q - 1) + 2\sigma(q)$ for $q = 2$ and every odd $q$. $c(3) = 2.896597974081$, $c(5) = 2.106967$, $c(7) = 1.882691$. In both characteristics the unordered-pair count has variance half its mean; $\mathbb{F}_2$/$\mathbb{F}_3$ differ by one factor 2 (double counting), not its square. Measured $\kappa_{\mathbb{F}_3} = 0.2711, 0.2760, 0.3039, 0.2929, 0.3229$ at $n = 12..16$.
2. $\kappa_{\mathrm{sr}}$ *is set by $L$-function zeros.* $\kappa_{\mathrm{sr}}(n) = c(n) \sum_{\deg d \le n-3} w_d [V(d) - V_{\mathrm{HL}}(d)]$, $V(d) = (1/\Phi(d)) \sum_{\chi\ne\chi_0} |\pi(n;\chi)|^2$. Moduli of degree $\le 12$ (1819 moduli, 48 million zeros, from polynomials of degree $\le 11$) give $\kappa_{\mathrm{sr}}$ to 0.003 at every measured $n$. The long-run mean 2.004 = 1.937 (moduli 1, $t^2+t+1$, the two cubics) + 0.067 (diagonal of degrees 4..12); the registered diagonal value 1.953 is not the long-run mean. Half of var $F$ comes from $(t^2+t+1)(t^3+t+1)$ and $(t^2+t+1)(t^3+t^2+1)$.
3. *Diagonal prediction (derived, H).* $V_{\mathrm{diag}}(d) = (2^n/n^2) \cdot g(d)$, $g(d) = \sum_{P\mid d} \deg P \cdot (|P| - 2)/(|P| - 1) - 2 + 2/\Phi(d)$.
4. *Golden law (proved exactly, N6).* For $P = t^4+t+1$ (and its images) and the 8 faithful characters of $\mathbb{F}_{16}^{\ast}$, the two zeros satisfy $\rho_1 = \zeta_5^{\pm e}\rho_2$. So $|\pi(n;\chi)|^2 n^2/2^n \to |1 + \zeta_5^{en}|^2 = 4$, $\mathrm{golden}^2$ or $\mathrm{golden}^{-2}$ by $n$ mod 5. In $\kappa_{\mathrm{sr}}$: an exact period-5 pulse, +0.227 at $5 \mid n$ and −0.057 otherwise.
5. *Rational zero relations are Gauss-sum phenomena (HD).* They need an imaginary quadratic field (index-2 classes, or lifts whose subfield Gauss sum lies in $\mathbb{Q}(\sqrt{-7})$, $\mathbb{Q}(\sqrt{-15})$, $\mathbb{Q}(\sqrt{-5})$, $\mathbb{Q}(\sqrt{-11})$). In degrees 13–16 they occur only for $m = 3$ and $m = 15$ (lifts from $\mathbb{F}_4$, $\mathbb{F}_{16}$). Every registered prediction of the independent theory agent landed on the census data.
6. *Over $\mathbb{Z}$ (I, registered derivation, heuristic):* $\lambda_Z \to 1/2$, not 1, because $S(h) \cdot C_h = 1$ for every even $h$ (integer analogue of $S_0^2 Y(1) = 1$); over $\mathbb{F}_2$ there are two diagonals ($h = -h$), giving 1.

**Deviations and errors.** The G3 bar (set from $q = 2$ magnitudes) cannot separate $c(3)$ from 0; the meaningful number is the ±0.22 residual. N1's separation clause did not scale with 179 million pairs. N7's 5 % bar ignored the Möbius term $2^{-n/4}$. HD1/HD3 failed literally on one coincidence repeated on 6 primes (images under $t \to t+1$ and reversal); quad-precision confirmation was not registered. HD's calibration claim "(12,7) fits $2m(e/k)$" was wrong in the training data. K1's 192 unit-circle misses are root-finder limits at high multiplicity. In HD, one agent's first output is dated 5 s before the theory agent registered (that agent reports never reading it). No results files exist for H2–H4, I and J.

## 7. Night 16–17 Dec (23:00–05:25 UTC, 21 agents)

Sources: [nacht/MORNING.md](writeup/code/study/prereg/nacht/MORNING.md), [nacht/NIGHT.md](writeup/code/study/prereg/nacht/NIGHT.md), per-agent folders w1a…w11.

| agent | result | status |
|---|---|---|
| W1a | $\mathbb{Z}$: twin-pair class excess for every $d \le 60$ = zero diagonal, computed zero-free from $\log q$, digamma, $\mathrm{Re}\, L'/L(1,\chi)$; 55/58 within 3σ, aggregate 1.0009 | blind-tested (caveat: held-out range $10^9$–$10^{11}$ was on disk); known in literature (Fiorilli–Martin $b(\chi)$) |
| W1b | $\mathbb{F}_2[t]$: prime/twin errors at consecutive degrees anticorrelate, $\mathrm{corr}(n, n+m) = -2^{-m/2}/\bar{d}$ (trivial zero $u = 1$); 12/12, $\mathbb{F}_3$ 27/27; 15 laws, 11 pass | blind-tested |
| W2a | twin lag correlations from exact zeros of 3643 moduli (deg $\le 13$): 6/6 held-out pairs at degree 27, 28, errors $\le 0.0015$; dip (27,28) 8σ from smooth baselines | blind-tested (cutoff calibrated on training) |
| W2b | sparse $\mathbb{F}_2$ polynomials: Swan-type parity law for any odd weight (P1, P2), 0 exceptions on ~100k test polynomials, weights 3–13, degree $\le 1002$; irreducible density $8/n \times$ local factor | proved modulo Stickelberger–Swan (W6a); P1(a) partly Bluher 2006; period formula = Fredricksen–Hales–Sweet 1986 |
| W3a | digits of $\mathbb{F}_2$ primes: $\beta = (1 + \lambda)(1 - m) - 1$ per weight class, 44/44 fresh cells to degree 60; period-8 sign law 82/82; digit $i$ has variance $(i - 1)/n$ of random | blind-tested (agent glimpsed two raw test lines) |
| W3b | Chowla at $q = 2$: $C(n,h)$ Gaussian with the random-model variance (1.0011–1.0051, kurtosis 3.00); exact laws AS1, AS2, GL, AL; 22 laws, 19 pass | blind-tested; GL, AL later proved |
| W4a | zeros at $q = 2$: 25 % fewer close pairs than CUE at $N = 10$, predicted by the $\mathbb{F}_2[t]$ HL series, caused by prime powers; 12 laws, 8 pass | blind-tested (LAWS_2/3 semi-blind); number-field analogue known (Bogomolny–Keating 2013) |
| W4b | round 4's four-point bias closed by model Z (formula below); $\kappa(28)$ predicted 2.70307, measured 2.70152; $\kappa(29)$, $\kappa(30)$ within 0.0007 and 0.0003 | blind-tested ($n = 28$ blind; 26, 27 semi-blind) |
| W5a | races at $q = 2$: mod $t^3$, class 1 vs $1 + t$ follows −00−00−+ with period 8 (1/8 ahead, 1/2 tied, 3/8 behind; LI says 0.377/0/0.623); LI fails at $t^5$ (tied 0.125); 13 laws, 11 pass | blind-tested; table proved (W6a, not refereed); counts known (Cattell et al. 2003) |
| W5b | integers prime in $\mathbb{Z}$ and irreducible over $\mathbb{F}_2$: $R = D \cdot S/(P \cdot I) \to 2$; rest is local digit structure, 0.03–0.1 % at $L = 29..34$ | blind-tested (LAWS_1); LAWS_2/3 at $L = 31$ not blind |
| W6b | gaps between $\mathbb{F}_2$ irreducibles in integer order: 19 families, none failed; LOS-type repeat mod $t^4$ 0.0707 vs 0.125 (predicted 0.07068); carry-depth law 63/63 | blind-tested; $T(k) = 2^k - k - 2 + \varepsilon_k$ proved (W8a) |
| W7a | Law R (below), 0 exceptions in ~50M values, 1920/1920 cells; naive Bateman–Horn off by up to 17 % per $m$ | proved under $4m + 4 \deg b \ge 3 \deg c - 1$ (W8a); special case of Conrad–Conrad–Gross 2008 |
| W7b | all-torsion moduli ⇔ supersingular (Kronecker); C3 Stickelberger–Hodge law (below), 14,760 characters, 314 classes, degree 3–9; 20 claims, 12 pass | C3 proved (W8a); known in literature (Shiomi 2013 Thm 1.1; Böckle–Thakur 2017 Cor 4.4) |
| W8b | Linnik in $\mathbb{F}_2[t]$: 190/190 clauses; Linnik degree $M \approx D + 2\log_2 D - 1$ (bulk $M = D + 7$ at $D = 15$–$18$); extremes follow each modulus' own second moments (corr 0.79) | blind-tested |
| W9b | C3 over $\mathbb{F}_q$, $q = 3..27$: Theorem A (slope counts bounded by packing numbers $G_q$); twist polygon $\mathrm{TP} \le \mathrm{NP}$ in 6,478,237/6,478,237 pairs, equal in $\ge$ 99 % | Theorem A known for $q$ prime; TP bound proved next day (X4) |
| W10a | third-order HL closes 55–57 % ($j = 4$), 72–76 % ($j = 5$), 70–78 % ($j = 6$), 33 % ($j = 3$) of the Linnik tail deficit | blind-tested except $j = 5$ (numbers were in the launch prompt); 25–45 % open |
| W10b | general composition parity law for every even $q$, $L' = A^2 \ne 0$ (below); 12 claims, 11 pass | proved (second agent checked: W11, one fixable gap) |

**Main formulas**
- *Model Z for $\kappa$ over $\mathbb{F}_2[t]$ (W4b, no fitted parameter).* $\kappa(n) = k_4(n; \kappa_{\mathrm{sr}} = 2) + d_{3N}(n) + \mathrm{dev}(n)$. Here $k_4$ is the four-point HL value of round 4, $d_{3N}(n) = 3 \cdot \mathrm{base} \cdot (Q_4/2^n)/(N \cdot \mathrm{nadm})$ with $N = 2^{n-2}$ is a relative excess $3/N = 12/q^n$ of the four-point count (conjecture C1), and $\mathrm{dev}(n)$ is the zero fluctuation of $\sum E_{\mathrm{lin}}^2$, computed from $L$-function zeros. Bias explained at $n = 28$: 100.6 %; zeros remove 93 % of the bias variance.
- *Composition parity law (W10b, later paper).* For $q = 2^r$, $L$ monic of degree $d$ with $L' = A^2$, $R = \mathrm{Res}_x(A, L - t)$, $F$ monic of degree $k$ coprime to $R$:
  $\lambda(F(L)) = \lambda(F)^d \cdot \chi(k \cdot b_0 + b_1 \cdot s(F) + \ell(F'/F \bmod R^2/\mathrm{rad}\, R))$, $\chi = (-1)^{\mathrm{Tr}}$.
- *Law R (W7a, W8a).* $c = a^2 + t \cdot b^2$. For squarefree $h^4 + c$: $\mu(h^4 + c) = (-1)^m \cdot s_c(h \bmod b)$, $s_c$ an additive character mod each prime of $b$, closed form $s_c(r) = (-1)^{\mathrm{Tr}_b({c^{[2]}}^3/(b'^4(r^4 + c)))}$ (notation of the source). Corrected count = naive $\times \kappa$, $\kappa = 1 - (-1)^m\langle s_c\rangle \in \{0, 2/3, 6/7, \dots, 4/3, 2\}$. $X^8 + t^3$ (Conrad–Conrad–Gross) is the case $b = t$. Explicit modulus, character and trace formula not found in print.
- *C3, Stickelberger–Hodge (W7b, W8a).* $P$ prime of degree $d \ge 3$, $\chi_j$ a character of $P$: every slope of $\mathrm{NP}(L(u,\chi_j))$ is 0 or 1, and $\#(\text{slope } 1) = s(u \cdot j \bmod 2^d - 1) - 1$ for a unit $u$ per class, $s$ = binary digit sum. Corollary: no zero mod a prime is torsion, which gives the golden law; the Carlitz cyclotomic field $K(\Lambda_P)$ over $\mathbb{F}_2$ is ordinary for every $P$ (rediscovery).

**Deviations and errors.** W5a's premise (rational zeros at prime moduli) was wrong. Its census torsion zeros at orders 619–2875 were false positives of limit_denominator(3000). Not blind: W5b LAWS_2/3 at $L = 31$, W10a $j = 5$, W4a degree 11–12 for LAWS_2/3. One agent killed six bash processes it had not started (pattern kill); services were checked afterwards. W8a corrected W6b's "$|\varepsilon| < 0.02$ for $k \ge 4$" (false at $k = 6$: 0.0805).

## 8. Extra block 17 Dec (07:45–11:45 UTC, 13 agents)

Sources: [nacht/EXTRA.md](writeup/code/study/prereg/nacht/EXTRA.md), x1_integers … x13_referee, [x8_paper/PAPER.md](writeup/code/study/prereg/nacht/x8_paper/PAPER.md), [x2_parity/THEOREM.md](writeup/code/study/prereg/nacht/x2_parity/THEOREM.md) with THEOREM_CORRECTIONS_20261217.md.

| agent | result | status |
|---|---|---|
| X1 | model Z over $\mathbb{Z}$: $\kappa_Z \approx 0.27$–$0.29$; pure four-point HL misses by 6–7σ at every blind $x$; with $c = 3$ all 6 blind $x$ within ±3σ (−0.30, +0.15, −0.49, +0.89, −1.04, −1.76σ) | blind-tested; $c$ trends down at the largest $x$ (2.55, 2.21); later rejected (block 3) |
| X2, X3 | parity theorem in residue and character form, refinements (a)–(d), Corollaries $\mathrm{GL}_q$, $\mathrm{AL}_q$, TB, S, I; referee: 6,440 $L$ over $\mathbb{F}_2..\mathbb{F}_{16}$, 0 failures | proved (second agent checked), with 5 statement corrections; novelty not settled (Kim–Koepf 2010 full text unread) |
| X2 (Cor. I) | density of irreducible $P(L)$ given $\lambda = -1$ is $c/d$ times naive, $c = 2$ for $S_d$; pooled $c$ 1.82–2.16 in 18 pools | proved; blind-tested |
| X2 C3, X3 CONJ_1 | guessed TB count $(d+1)/2 \cdot 2^{(d-3)/2}$: 96, 224 predicted, 136, 392 true; affine-subspace structure fails from $d = 10$ | failed |
| X4, X6 | twist polygon $\mathrm{NP} \ge \mathrm{TP}$ for every $q = p^r$; ~18M fresh pairs, 0 violations | proved (second agent checked); an instance of Newton $\ge$ $\mu$-ordinary (Moonen; Li–Mantovan–Pries–Tang); the Carlitz signature computation $f(m) = a(m)$ is new per the source |
| X4 LAWS_2 M4 | failure density $1/q$ | failed ($q = 19$, $d = 3$: 0 vs 120; $q = 7$, $d = 6$) |
| X7 | $G_q = L_{\mathrm{BT}}$ for every $q = p^r$, $d$, $m$ (closes W9b's min-max step and X4's C3 gap) | proved (re-derived by hand by the main session) |
| X9 | Euler factor at infinity in sharp Corollary S is $(1 - \chi(b_0)u)$, not $(1 - u)$: 40/40 ($q = 2$), 20/20 ($q = 4$) | computed (registered check) |
| X10 | odd $d$, $A$ squarefree: $L$ is TB iff $\mathrm{Tr}_{\mathbb{F}_2[x]/(A)}(L^i (D_2L)^3(D_3L)^{-2}) = 0$ for $i < a$; blind $d = 17$ 536/536, $d = 19$ 1304/1304; $\mathrm{TB}(17) = 2484$ | blind-tested; no proof; non-squarefree case open |
| X11, X12, X13 | $\chi(b_0) = (q/d)$ (Jacobi) for odd $d$, 90/90; even $d$ with $l_{d-1} \ne 0$ by the top two coefficients, 36/36; referee 312 $L$, 0 mismatches | proved (second agent checked); even $d$ with $l_{d-1} = 0$ open |
| X5 | $c$ at $x = 2^{26}..2^{28}$: 2.99, 2.66, 2.51, 2.56 (mean $2.68 \pm 0.17$); $\chi^2$: $c = 3$ 4.61, $a + b/\log x$ 0.98 | UNDECIDED by the registered rule |

**Main formulas**
- $\mathrm{GL}_q$ *($L'$ constant).* $\lambda(F(L)) = \lambda(L)^{k+1} \cdot \lambda(L + s(F))$; $a \mapsto \lambda(L)\lambda(L + a)$ is an additive character of $\mathbb{F}_q$. For $L = x^2 + x$ over $\mathbb{F}_2$: $\lambda(F(x^2 + x)) = (-1)^{s(F)}$.
- $\mathrm{AL}_q$. $L = b + \sum_{i=0}^{e} a_i x^{2^i}$, $a_0 a_e \ne 0$, $e \ge 3$ ($\deg L \ge 8$): $\lambda(F(L)) = +1$ for every monic $F$ and every even $q$ ($\mathrm{AGL}(e,2)$ acts by even permutations).
- *Refinements.* $b_1 = 0$ if $4a + 2 > d$ (all odd $d$); $b_1 = l_{2a+1}^{-2}$ if $d = 4a + 2$; tame critical values drop out of the modulus. Coprimality $\gcd(F, R) = 1$ is essential (34/40 random $L$ fail without it).
- *Corollary I, prime $d$.* $c = d(d - 1)/|N_{G_0}(C_d)|$ if $G_0 \le A_d$, else $2d(d - 1)/|N_{G_0}(C_d)|$. Examples: $S_d$, $A_d$, $\mathrm{AGL}(1,d)$: 2; cyclic $C_d$: $d - 1$; dihedral $D_d$: $(d - 1)/2$ if $d \equiv 1 \pmod 4$, $d - 1$ if $d \equiv 3 \pmod 4$ (checked: $D_7$ 6.001, $D_{13}$ 5.999, $D_{17}$ 8.002).
- *Odd characteristic (Theorem 3, known in substance).* $\lambda(F(L)) = \lambda(F)^d \cdot \varepsilon^k \cdot (F/D_1)$, a Jacobi symbol modulo the odd-multiplicity part of $\mathrm{disc}_x(L - t)$.
- *TB counts over $\mathbb{F}_2$ (open, no formula).* Odd $d = 3..15$: 2, 6, 16, 40, 136, 392, 810. Even $d = 4..16$: 4, 12, 40, 124, 410, 1064, 3214.

**Deviations and errors.** Referees found: Theorem 1's literal form false (residue at $\infty$ missing; counterexample $L = x^3$, $F = t + 1$); Corollary S needs $\gcd(F, R) = 1$; Corollary I's value list incomplete; a C3 gap in X4. X5 found a T3 bug in X1's code (effect 0.0003; verdicts stand). X11's control C failed 63/90 through a wrong measurement rule at $a = 0$ (explained post hoc). Four log times were first estimated, then corrected from file times.

## 9. Block 3 (17–18 Dec, 22:12–05:10 UTC, 14 agents; X14 ran 18:06–20:46)

Sources: [nacht/BLOK3.md](writeup/code/study/prereg/nacht/BLOK3.md), x14…x28, [x25_paper_v2/PAPER_consec_v2.md](writeup/code/study/prereg/nacht/x25_paper_v2/PAPER_consec_v2.md), x20/RESULTS_x20.md, x21/RESULTS_x21.md, x24/THEORY_x24.md, x26/RESULTS_x26.md, x28/RESULTS_x28.md.

| agent | result | status |
|---|---|---|
| X14 | $c$ at $3.4 \cdot 10^8$, $4.3 \cdot 10^8$, $2^{29}$: weighted $c$ $2.836 \pm 0.231$ (joint $2.743 \pm 0.136$); $M_{\mathrm{const}}$ vs $M_{ab}$ UNDECIDED | blind-tested (rule: undecided) |
| X15 | removing zero noise from $\kappa$: blind rms 0.0043 → 0.00286; weighted $c$ $2.853 \pm 0.113$ | blind-tested |
| X16 | derived $c_{\mathrm{th}} = (8/3)b + 2\sum 1/\vert\rho\vert^2 = 3.3125$, $b = (\gamma + \log 2\pi)/2$ | failed ($\chi^2$ 14.79 > 11.34) |
| X17 | audit of the four-point term $T_4$: no bias (old − new $+0.00025 \pm 0.00126$); new estimator 2.6–4× smaller error | computed (registered) |
| X18 | exact window identity $c_{\mathrm{win}} = 4 + (7/2)\gamma - \tfrac{1}{2}\log 2\pi - (5/2)\log 2 = 3.36845$; no finite-$x$ law; six causes ruled out | failed on known data (not blind) |
| X19 | Möbius/Liouville energy: $\kappa \to 1$ ($\vert\kappa - 1\vert = 1.2 \cdot 10^{-4}$ at $2^{28}$, 8 blind $x$), no $c$ analogue ($W_1 = 0$); own sign law and constant-$z$ law failed in round 2 | blind-tested ($\kappa \to 1$); own laws failed |
| X20 | HLc for consecutive-prime residues, $z = 23$: 25/25 blind at $10^{13}$–$10^{17}$; R2 failed (bug) | blind-tested; R2 failed |
| X21 | round 2, frozen tolerances, $z = 113$, $10^{18}$, $4 \cdot 10^{18}$, $10^{19}$, fresh moduli 9, 11, 16 and triples: all rules pass | blind-tested |
| X22, X25 | referee and paper v1, v2: all numbers re-derived from stored counts; corrected $q = 7$ constants | computed (second agent checked) |
| X23 | decisive race $c = 3$ vs $a + b/\log x$ at 6 fresh $x$ ($1.4 \cdot 10^8$–$4 \cdot 10^8$) | $c = 3$ failed ($\chi^2$ 30.59 > 16.81); $M_{ab2}$ wins ($\Delta\chi^2$ 26.81) |
| X24 | second-order theory: $d_1 = (3/4)c_1$; found the character bug; next-order tail HLc2 cuts $z$-drift 3–11× | heuristic; R-A1..3 blind-tested, R-A4 failed |
| X26 | the constant 3/8 ($R_3(h) \sim (9/4)h\log^2 h$, ordered) | known in literature (De la Bretèche, arXiv 2410.02480, Thm 1.1, proved; Kuperberg §5 numerically); class form $(3/8)\theta_Q^2$ not found in print |
| X27 | referee of X23: stands; fair $c = 2.661 \pm 0.082$, 3 is 3.1–4.1σ away; $K$ (mean linear energy) exactly collinear with $c$, shared | computed (second agent checked) |
| X28 | $K_{\mathrm{th}}(2310) = 1.771$ from character zero sums under GRH; frozen 1.825 within 0.5 se; $c \to 2.638 \pm 0.066$; $c = 3$ needs $K \ge 2.069$ (17 % above theory) | computed (not blind; post hoc) |

**Main formulas**
- *HLc, the all-orders consecutive-prime bias (X20, X21; model of Granville 1995).* Remove the integers with a prime factor $\le z$; keep each survivor independently with probability $\rho = 1/(\kappa_z \log y)$, $\kappa_z = \prod_{p\le z}(1 - 1/p)$. With $c = q/(\varphi(q)\log y)$ and $U_h = \{0 < t < h : (t + a, q) = 1\}$, the model probability that $n \equiv a$ and $n + h$ are consecutive "primes" is
  $\sum_{A\subset\{0,h\}} \sum_{T\subset U_h} (-1)^{|T|} S_{q,0,z}(A \cup T) \cdot c^{2+|T|}(1 - c)^{|U_h|-|T|}$
  (Lemke Oliver–Soundararajan's (2.9) with $S$ truncated at $z$; an exact identity). It is summed exactly by a forward recursion ($g \leftarrow (1 - \rho)g$, $g_{n \bmod q} \mathrel{+}= \rho$). Primes above $z$ are added at pair level:
  $$\delta_{\mathrm{HLc}} = \delta_{\mathrm{SIEVE}}(z) + \delta_{\mathrm{PAIR}}(S_q) - \delta_{\mathrm{PAIR}}(S_{q,z}).$$
  No constant is fitted to prime data.
- *Blind accuracy.* Round 1 ($z = 23$, windows $4 \cdot 10^{10}$ at $10^{13}$–$10^{17}$, $q = 3, 4, 5, 7, 8$): $E_{\mathrm{HLc}} = 1.0 \cdot 10^{-4}$–$6 \cdot 10^{-4}$, $E_{\mathrm{LOS1}}/E_{\mathrm{HLc}} = 19$–$78$, $E_{\mathrm{PAIRinf}}/E_{\mathrm{HLc}} = 9$–$31$, $E_{\mathrm{HLc}}/\sigma = 1.8$–$4.6$. Round 2 ($z = 113$, windows $10^{11}$ at $10^{18}$, $4 \cdot 10^{18}$, $10^{19}$, $q$ up to 16): $E_{\mathrm{HLc}} = 4 \cdot 10^{-6}$–$2.3 \cdot 10^{-4}$ (0.1–1.3σ), $E_{\mathrm{LOS1}}/E_{\mathrm{HLc}} = 53$–$1004$, $E_{\mathrm{PAIRinf}}/E_{\mathrm{HLc}} = 18$–$409$.
- *Same last digit ($q = 5$ tables).*

  | window | data | HLc | LOS1 |
  |---|---|---|---|
  | $10^{13}$ | 0.19971 | 0.19984 | 0.20456 |
  | $10^{15}$ | 0.20526 | 0.20535 | 0.20906 |
  | $10^{18}$ | 0.21146 | 0.21145 | 0.21424 |
  | $10^{19}$ | 0.21309 | 0.21311 | 0.21565 |

- *Second order (X24, heuristic).* $\delta(a,b) = c_1(LL/L) + d_1(LL/L)^2 + c_2/L + \dots$, with $d_1 = (3/4)c_1 = (3/8)(1 - \varphi(q)[a = b])$. $d_1$ comes entirely from connected three-point sums $U(H) \sim A_{00}\log^2 H$ with $A_{00} = (3/8)\theta_q^2$, $\theta_q = \prod_{p\mid q}(1 - 1/p)$, and $A = 0$ off the class $(0,0)$. Pair terms contribute exactly 0 to $d_1$. A second-order truncation cannot beat $(LL/L)^3 \approx 7 \cdot 10^{-4}$ at $10^{19}$, while HLc errors reach $4 \cdot 10^{-6}$.
- *Share of LOS1 → HLc shift carried by LOS's own retained (pair) terms:* 0.56–0.61 ($q = 3$), 0.33–0.38 ($q = 5$), 0.50–0.58 ($q = 7$), 0.99 ($q = 16$). The split depends on the formulation.
- $c$ *over $\mathbb{Z}$ (X1 convention).* $\kappa_Z = 1 + T_3 + T_4 + c \cdot W_1/D$, $T_3$, $T_4$ = three- and four-point HL terms, $W_1 = \sum S_4(h,d)$ over non-degenerate tuples $\approx 2\sum_h S(h)^2(x - h)$. Corrected $c$ at 1.4, 1.8, 2.5, 3.2, 3.6, $4.0 \cdot 10^8$: 2.669, 2.751, 2.876, 2.613, 2.617, 2.415; weighted $2.661 \pm 0.066$. Winning model $M_{ab2}$: $c = 1.21 + 27.7/\log x$.
- $K_{\mathrm{th}}$ *(X28).* $K = \tfrac{1}{2}(Q_0/\varphi^2)^2 \sum_{q^*\mid Q_0/2} W(q^*) \sum_{\chi^* \text{ prim mod } q^*} \sum_\rho I(\rho)/|\rho|^2$, $I(\rho) = \int_0^1 |(1 - u)^\rho + s(1 - u^\rho)|^2\,du$. $K_{\mathrm{th}} = 0.1848, 0.3747, 0.7114, 1.2062, 1.7710$ for $Q_0 = 2, 6, 30, 210, 2310$.

**Deviations and errors.** A bug in X20's characters() (generators treated as independent; wrong mod 7 and 16) made LOS1 seem to have the wrong sign in 8/36 cells mod 7; corrected: 0/36. R2 stays FAIL as registered. The bug sat in three agents before X24 found it; HLc does not use these characters. The main session's "60–80× better" was wrong (19–25 round 1, 53–66 round 2 for $q = 7$). X24's "new constant 3/8" was known. "Higher-order terms are the whole second-order effect" was wrong (X22). Round 2's tolerances and $z = 113$ used round 1 data; round 1's tolerances came from the known range $10^8$–$10^{12}$. The multinomial $\sigma_{\mathrm{cell}}$ is only roughly checked (observed/expected 0.35–1.4). Prior art: the idea is informally in Tao's blog comment of 28 April 2017 (sieving by 7, 11, 13 "converges fairly rapidly to the numerical data"); Wu 2019 identifies the discarded terms without evaluating them; Lichtblau 2019 was not accessible.

## 10. Blocks 4–6 (18 Dec, 09:09–17:35 UTC)

Sources: [nacht/BLOK4_5_6.md](writeup/code/study/prereg/nacht/BLOK4_5_6.md), [REVIEW_ANGLES.md](writeup/code/study/prereg/nacht/REVIEW_ANGLES.md), x29…x35, [x34_z_cluster/RESULTS_x34.md](writeup/code/study/prereg/nacht/x34_z_cluster/RESULTS_x34.md), [x35_null/RESULTS_x35.md](writeup/code/study/prereg/nacht/x35_null/RESULTS_x35.md).

| agent | result | status |
|---|---|---|
| X29 | $c$ per band $h/x$: $3.396 \pm 0.158$, $3.097 \pm 0.133$, $2.488 \pm 0.104$, $1.903 \pm 0.089$; total 3.00 ($2^{20}$–$2^{24}$) → 2.71 ($1.3$–$4.6 \cdot 10^8$) | flat profile failed ($\chi^2$ 90.3 > 11.34); R3a, R4a/c/d pass, R4b failed |
| X30 | HLc at $z = 2003$ for the joint law of consecutive gaps $(g_1, g_2)$: 8/8 rules in 3 fresh windows $2 \cdot 10^{17}$, $7 \cdot 10^{18}$, $1.5 \cdot 10^{19}$; lag-1 corr −0.012233 (data) vs −0.012200 (HLc) vs −0.003523 (naive); equal-gap share 0.012824 vs 0.012820 | blind-tested; $z = 113$ fails for gaps; marginal gap law to all orders known (Brent 1974) |
| Review | single $c$ is the wrong object; prime-power term flat in $x$ (0.185–0.196 $W_1$), not $6.5/\sqrt{x}$; errors about 25 % too small | computed (one light check) |
| X31 | $\mathbb{F}_2[t]$: the 3 = six pairs × pair excess $1/(2N)$; cell superposition $r_3 = 0.03 \pm 0.09$ on 5 fresh $n$; odd $q$ coefficient $6q/(q - 1)$, real value drops below it at $q = 3$ ($c_{\mathrm{tot}}/c_K$ 0.76) and $q = 7$ (cycle 6 failed) | blind-tested (5 pass, 1 failed, 1 not run) |
| X31 (Z) | short-interval variance $V/h = \log(N/h) - \hat{K}$, $\hat{K} = 2.4078$ vs $\gamma + \log 2\pi = 2.4151$ at 6 fresh windows $10^9$–$10^{12}$; third moment from exact triple singular series, 0/30 over 3 sd | blind-tested; theory known (Montgomery–Soundararajan) |
| X32 | sum channel: $c(x) = A - 0.1679\ln x$ | failed (slope $-0.071 \pm 0.011$) |
| X33 | same question over $\mathbb{F}_q[t]$: no deficit without norm-3 primes (13 fresh points); three laws for the $q = 3, 5$ deficit | cycle 1 blind-tested; cycles 2, 3, 3b failed; post hoc $r_K/u = -0.0268 \pm 0.0010$ at $q = 3$ |
| X34 | missing term over $\mathbb{Z}$: cross term ruled out ($\le 0.008\,W_1$); $K_{\mathrm{first}} = 3.57$; residual $r$ negative and growing; weight $S(h)$, not $S(h)^2$ | 4 pass, 2 failed of 6 registered; $\varepsilon$ form post hoc, one weak replication |
| X35 | null control: same pipeline on random sieves where truncated HL is exact gives zero | blind-tested (UNBIASED); 6 of its own forecasts failed |

**Main formulas**
- *Where the 3 comes from ($\mathbb{F}_2[t]$, X31).* Exactly $\sum_{g\ne0} A(g) = I(I - 1)$; numerically exact ($2 \cdot 10^{-6}$) $\sum_{g\ne0} S(g) = N - n/4 - \tfrac{1}{2}$ in $u$-space, $N = 2^{n-2}$. With $N/I = n/4 \cdot (1 + O(2^{-n/2}))$: $\sum E = \mathrm{base}/2$, a relative excess $1/(2N)$ per pair. A four-tuple has six pairs: $6/(2N) = 3/N$. Odd $q$: $\sum_{g\ne0,\, \deg g<n} S(g) = q^n - n - q/(q - 1)$ (14 fresh $(q,n)$, deviation $\le 1.3 \cdot 10^{-4}$), excess $(q/(q - 1))/q^n$ per pair, coefficient $6q/(q - 1)$. Measured $c_{\mathrm{tot}} = 3 \cdot c_{\mathrm{lin,tot}}$ (3.13, 3.42, 3.01, 2.80, 2.69 at $n = 20..24$), not 3.
- *Decomposition over $\mathbb{Z}$ (X34, post hoc form).* With $L_W$ the linear part built from residues mod $W$ and $Q_W = E - L_W$:
  $\sum_h E^2 = D(1 + T_3 + T_4 - \varepsilon) + K_{\mathrm{first}} \cdot W_1$, $K_{\mathrm{first}} = 3.57$, $\varepsilon$ = 1.3–1.5 % of $D$ (1.39, 1.40, 1.49, 1.26 % in four $x$ groups; 1.45 % at two fresh $x$). By band $\varepsilon \approx 2.1(1 - \theta)$ %. In $W_1$ units $r = -\varepsilon D/W_1 = -0.0030(\ln x - 1)^2$, so $c(x) = 3.57 - 0.0030(\ln x - 1)^2$; as a fitted line $c = 3.980 - 0.0677\ln x$ (out of sample at $7 \cdot 10^7$, $10^8$: 2.665 measured, 2.745 line). $r = -0.33$ ($3 \cdot 10^4$–$4 \cdot 10^5$), −0.61 ($2^{20}$–$2^{24}$), −0.86 ($2.4$–$4.8 \cdot 10^7$), −0.94 ($7 \cdot 10^7$, $10^8$), −0.90 ($1.3$–$4.6 \cdot 10^8$). No derivation of $\varepsilon$.
- *Null control (X35).* Random sieve: one random class removed per odd prime $l \le z$, constant weight; every $k$-point expectation is exactly the $z$-truncated singular series. Same code path. $\varepsilon_{\mathrm{null}} = -0.008 \pm 0.035$ % of $D$ (exact mode, $2^{17}$–$2^{19}$, 3000 realisations), +0.041 ± 0.047 % (Monte Carlo mode, $2^{20}$, $2^{22}$, 1600 realisations); with log weights +0.13 ± 0.17 %. The primes' 1.3–1.5 % is 30 sd from what the pipeline can produce. One random-sieve realisation scatters by 1.6–2.0 % of $D$ but decorrelates within two octaves (corr 0.20–0.27 at $2x$, 0.02 at $8x$); the primes hold their value over 14 octaves.
- *Origin effect in pinned sieves (X35, unplanned, then registered).* The window $[1, x]$ of a sieve pinned at $a_l = 0$ has 0.81–0.88 of the bilinear energy $\sum(E - L_W)^2$ ($W = 2310$) of an average translate, below every translate in 12/12 cases. Band profile 1.33, 1.14, 0.90, 0.50 % (primes 2.00, 1.79, 1.22, 0.60 %: passed); class weight $3\nmid h : 3\mid h = 0.82$ (primes 1.6: failed).

**Deviations and errors.** X29 was stopped by accident; its queues ran on and the main session ran the registered verdicts unchanged. X29's REG_3/REG_4 came from data already seen. X32 was registered by the main session and failed. X33 was cut off by a usage limit and resumed; engine overflow at $q = 17, 19$ was caught by gates. X34 cycles 1, 2 failed (absolute $K_{\mathrm{first}}$ level; form $A + B/\ln x$). X35: P5, P7, P7b, P8b, P3a, P3b failed; a shell bug lost two runs, which were redone by hand. X35 cycle 3: the formal HL bilinear reference moves by +4.5 % of $D$ ($W = 2$) and +0.4–0.6 % ($W = 210, 2310$, $x = 8192$ only) between a sieve cut at $x^{0.56}$ and the full product, so "true − HL" at the 1 % level refers to a formal reference.

## 11. Block 7 (18 Dec, 18:51–19:37 UTC, 1 agent): where the deficit lives

Sources: [nacht/BLOK7.md](writeup/code/study/prereg/nacht/BLOK7.md), [x36_distributie/RESULTS_x36.md](writeup/code/study/prereg/nacht/x36_distributie/RESULTS_x36.md). Seven registered cycles. The main session checked two shifted windows with its own direct program (no FFT): equal to 12 digits.

| cycle | question | verdict | key number |
|---|---|---|---|
| 1 | (P) pinned totals or (O) origin, as numbers | derived | a finite number of pinned totals is worth $\le 1/N_1$ (0.004 % of $D$ at $2^{18}$) |
| 2 | $\varepsilon$ on $[kx, (k+1)x]$, $x = 2^{18}$ | ORIGIN, narrowly | near $0.333 \pm 0.238$ (threshold 0.35); far $k = 64$–$128$: 0.10 ± 0.09 % (12.8 se below origin 1.20 %); middle $k = 4$–$15$: −0.01 ± 0.15 % |
| 2b | small shifts $y = x/8$, $x/4$, $x/2$ | CONTINUOUS | $\varepsilon/\varepsilon_0 = 1.14 \pm 0.04$, $1.07 \pm 0.10$, $0.74 \pm 0.05$ |
| 2c | very far, $k = 1024$–$1087$ | no deficit | −0.02 ± 0.09 % |
| 3 | coin on $x^c$-rough numbers (prime vs product of two) | failed | $\kappa_g = 1.45$–$1.67$ on all lags; on clean lags 1.09 → 0.97 for $c = 0.34 \to 0.48$, flat in $\theta$ |
| 4 | same window test in $\mathbb{F}_3[t]$ ($n = 9$), $\mathbb{F}_5[t]$ ($n = 6$) | UNDECIDED | $\phi = 0.0285, 0.0163, 0.0119 \pm 0.0063, -0.0082 \pm 0.0024$ at $N = 9, 10, 11, 13$ |
| 4b | other $n$ over $\mathbb{F}_3$ | UNDECIDED; forecast failed | post hoc $n = 7$–$11$: 0.0236, 0.0156, 0.0057, −0.0073 at $N - n = 0, 1, 2, 4$ |

**What is established**
1. Far from the origin there is no deficit: the full HL value (four-point term plus the linear part) holds to 0.1 % of $D$ at $k \approx 10, 100, 1000$.
2. The deficit exists in windows at or near the origin: intact up to $y = x/4$, falling after, gone from $y = 2x$. $\varepsilon/\varepsilon_0 = 1.14, 1.07, 0.74, 0.77 \pm 0.34, -0.09, 0.15, 0, 0.08, 0$ at $y/x = 1/8, 1/4, 1/2, 1, 2, 3, 4\text{–}15, 64\text{–}128, \approx 1024$.
3. The origin value is soft: 1.38 % (X34 with X29's file), 1.20 % (exact $\sum L^2$), 0.96 % (realised diagonal). So "1.0–1.4 %".
4. In $\mathbb{F}_3[t]$ the residual fades the same way with $N - n$; the threshold was not met.
5. Both registered main-session predictions failed: "the deficit persists in a shifted window" and "$\kappa_g = 1$ at $c = 0.34$, profile $1 - \theta$".

**Post hoc, untested.** The deficit lives where the window's prime count is still pinned ($\mathbb{Z}$: between $y = x$ and $2x$; $\mathbb{F}_q[t]$: $N \le n + 1$). It may follow the share of numbers in the window that are products of two primes both above $\sqrt{y}$; crude measure $(\ln(1 + x/y))^2/2 = 2.4, 1.3, 0.60, 0.24, 0.08, 0.04$ at $y/x = 1/8 \dots 3$. $\kappa_g$ crosses 1 near $c \approx 0.395$; the sieve-then-coin depth where $e^\gamma \omega(1/c) = 1$ is $c = 0.4027$ (the grid is too coarse to call this a match).

**Weak spots.** No random control of the shifted reference with log weights; the reference moves by 26 % of $D$ between origin and far windows ($\sum Q^2/D$: 0.197 at the origin, 0.455 far), while the effect is 1.2 %. The ORIGIN verdict hangs on $k = 2, 3$ ($k = 1$ gives 1.13 / 0.15 / 1.57). A frozen verdict script divided by zero after data; one line was patched, rule and data unchanged.

## 12. Open questions

1. A derivation of $\varepsilon$ (the 1.0–1.4 % deficit at the origin) and of why it fades between $y = x/2$ and $2x$; random control of the shifted reference (BLOK7 proposal 1). **Half done (21 Dec 2026, [origin-deficit-derivation.md](writeup/code/study/notes/origin-deficit-derivation.md)):** for the pinned sieve $E_0^2 = E_{\mathrm{gen}} + M + F$ exactly, with $M$ the Hardy–Littlewood four-point cross-correlation of the window with its mirror image (proved; gives the sign, the fade by $y = X$ and the order of magnitude, but overshoots 2–4× at $u = 2$ and is class-neutral); the remainder $F$ (HL's failure on the window × mirror-window count) stays open.
2. The class weight of the origin effect (pinned sieves 0.82, primes 1.6).
3. $c$ over $\mathbb{Z}$ as a function: constant $\varepsilon$ (zero near $x = 3 \cdot 10^{15}$) or line $3.98 - 0.068\ln x$ (zero near $\ln x = 59$); neither is trusted beyond a decade or two past $4.6 \cdot 10^8$.
4. Odd $q$: why $c_{\mathrm{tot}}$ drops below $6q/(q - 1)$ at $q = 3$ and 7. **Sharpened (21 Dec 2026, [x33_fq_cluster/DEEPEN_21DEC.md](writeup/code/study/prereg/nacht/x33_fq_cluster/DEEPEN_21DEC.md)):** the residual is a connected four-point term (pair superposition predicts $< 10^{-6}$ per class), flat in $n$, $0.022 \pm 0.002$ of Poisson on the classes $k_{lin} = 0..2$ and $0.047 \pm 0.005$ where all three linear primes divide the shift; same object as item 10's cumulants. **Reframed (22 Dec, [FOURIER_22DEC.md](writeup/code/study/prereg/nacht/x33_fq_cluster/FOURIER_22DEC.md)):** the shifted four-point sum is the fourth moment of the irreducibles' Fourier transform, and HL predicts zero pair-count variance at leading order (lemma), so $\varphi_0$ is a secondary-term variance of Montgomery–Soundararajan type: $\varphi_0(3) = 0.027 \pm 0.002$ (odd $n$), $\varphi_0(5) = 0.012 \pm 0.001$ ($n = 6..8$, after the quadratic-character term, [CHARTERM_22DEC.md](writeup/code/study/prereg/nacht/x33_fq_cluster/CHARTERM_22DEC.md)); the $n = q$ points are anomalous. Open: the fixed-$q$ secondary terms in closed form.
5. The $1/n^2$ term of $\kappa$ over $\mathbb{F}_2$: the $S$-weighted piece oscillates ($\kappa_{\mathrm{sr}} = 2 + F(n)$); the four-point conjecture's own error $+210/n^2$ has no derivation.
6. HLc: $z \to \infty$ limit ($z = 23, 113, 2003$ used); where HLc breaks; true sampling variance of pair counts; Lichtblau 2019 chapter.
7. A proof of $A_{00} = (3/8)\theta_Q^2$ for $Q > 1$ and the off-class coefficients for odd $Q$ (R-A4 failed for $Q = 5$).
8. Parity law novelty: Kim–Koepf 2010 full text; relation to Conrad–Conrad–Gross.
9. TB counts (no formula); TB criterion for non-squarefree $A$; $\chi(b_0)$ for even $d$ with $l_{d-1} = 0$; exact conductor $j_\pi$.
10. Linnik tail in $\mathbb{F}_2[t]$: 25–45 % of the deficit unexplained. **Closed (21 Dec 2026, [w10a_third/DEEPEN_21DEC.md](writeup/code/study/prereg/nacht/w10a_third/DEEPEN_21DEC.md)):** the fourth cumulant closes it to 91 %, the fifth to 97 %, uniformly in $D = 13..16$, $j = 2..5$ (ratio 0.3 per order); each excess cumulant is an exact $r$-point character sum over $\chi_1 \cdots \chi_r = 1$, i.e. a connected zero correlation of the family (proved from the $L$-polynomials, checked to $10^{-14}$). HL of order 3 and 4 gives $\varepsilon_3$ (97 ± 3 %) and $\varepsilon_4$ (99 ± 2 %) at $D = 15, 17$ ([HL4_22DEC.md](writeup/code/study/prereg/nacht/w10a_third/HL4_22DEC.md), sieve model as exact HL identity): the Linnik tail is Hardy–Littlewood to fourth order; a connected remainder of the $q = 3$ size is excluded at the 0.3 % level in this $q = 2$ statistic.
11. Rational zero relations: the (6,9) family and order 9 on degree 6 do not fit the lift picture.
12. Round 3, H2–H4, I and J have no written verdicts.

## 13. Lessons (method)

1. Sum singular-series products as log1p terms; a product over $Q \approx 2^{53}$ in plain floating point gave a fake 3.8 % excess.
2. Derive tolerances from known error terms (e.g. the Möbius term $2^{-n/4}$ at even $n$), not from round numbers or by analogy with another statistic.
3. Exactness and rationality tests: register a second-stage confirmation (quad precision or exact algebra) up front. Chance hits come in orbits of 6 ($\mathrm{PGL}_2(\mathbb{F}_2)$ images): count clusters, not hits.
4. "No hits in a band" clauses must scale with the number of trials.
5. Register before launching any background computation and before listing output directories.
6. Check a comparator's code independently before registering it; a character bug sat in three agents and made a published law look wrong.
7. Cross-check a validation script against a known total before trusting a comparison (a column-index bug gave correlation 0.89 instead of 0.99999).
8. Prefer the exact full family to a sample: sampled $\kappa_{\mathbb{F}_3} \approx 0.63$ was wrong; the full family gives 0.32 with limit $1/2$.
9. One-parameter fits read $1/n^2$ curvature as a different constant ($c_0 = 8$ against the derived 9.92); fit with all orders that matter, or derive.
10. A "constant" fitted over a short lever in $\log x$ (5 %) is a value at that $x$, not a limit.
11. Shared engines and shared constants make errors look independent when they are not; the true scatter was 1.21–1.27× the stated error.
12. Run a null control through the same code path on synthetic sets where the theory holds exactly; it separates pipeline bias from a property of the primes.
13. Logarithmic densities weight small $x$ heavily; a pass rule on log density must allow for that.
14. Check validation constants against their source, not memory.
15. Novelty from abstracts is weak: in three nights, three rediscoveries and one "new" constant that was already proved. Read full texts before claiming "new".
16. Referees of the same kind find arithmetic and wording errors, not shared blind spots.
17. Stop processes by PID, never by pattern; a wait loop matched by pgrep -f can match itself.

## 14. Files

All paths are relative to the repository root. The originals were in /home/bas/tien-experimenten.

| part | registrations | results | engines and data |
|---|---|---|---|
| round 1 | [prereg/PREREG.md](writeup/code/study/prereg/PREREG.md) | [prereg/RESULTS.md](writeup/code/study/prereg/RESULTS.md) | prereg/*.c (beurling, classno, dgk, ff, linnik, liouville, omega), ff*.py, e4.py, e6.py, e*.txt |
| round 2 | [ronde2/PREREG.md](writeup/code/study/prereg/ronde2/PREREG.md) | [ronde2/RESULTS.md](writeup/code/study/prereg/ronde2/RESULTS.md) | ronde2/walk.c, hl.c, analyse.py |
| round 3 | [ronde3/PREREG.md](writeup/code/study/prereg/ronde3/PREREG.md) | none | none |
| round 4 | [ronde4/PREREG.md](writeup/code/study/prereg/ronde4/PREREG.md) | [ronde4/RESULTS.md](writeup/code/study/prereg/ronde4/RESULTS.md), Q4_BRUTE.md, Q4_DP.md, Q4_POINT.md | f2twin.c, f3twin.c, fwht.c, fold.c, kappa*.c, q4*.c, ssum*.c, bderive*.py, n2derive.py, Q4_REQUIRED.txt, INGREDIENTS.txt |
| round 5 | [ronde5/PREREG.md](writeup/code/study/prereg/ronde5/PREREG.md); */PREDICTIONS*.md (+ .sha256) | g_cq/REPORT.md, k_zeros/REPORT.md, n_galois/REPORT.md, hd/RESULTS.md | ronde5/g_cq, h_kr, i_integers, j_signs, k_zeros, n_galois, hd |
| night 16–17 Dec | w*/LAWS_*.md, PREDICTIONS.md, CONJ_*.md (+ .sha256) | [nacht/MORNING.md](writeup/code/study/prereg/nacht/MORNING.md), [nacht/NIGHT.md](writeup/code/study/prereg/nacht/NIGHT.md) | nacht/w1a_integers … w11_referee |
| extra block 17 Dec | x1…x13 PREDICTIONS/LAWS/CLAIM/CONJ files | [nacht/EXTRA.md](writeup/code/study/prereg/nacht/EXTRA.md), [x8_paper/PAPER.md](writeup/code/study/prereg/nacht/x8_paper/PAPER.md), x2_parity/THEOREM.md, x4_twist/PROOF.md (+ corrections) | nacht/x1_integers … x13_referee |
| block 3 | REG_*/REGISTRATION_*/RULES_* | [nacht/BLOK3.md](writeup/code/study/prereg/nacht/BLOK3.md), [x25_paper_v2/PAPER_consec_v2.md](writeup/code/study/prereg/nacht/x25_paper_v2/PAPER_consec_v2.md), RESULTS_x20/x21/x23/x26/x28 | nacht/x14_c3more … x28_Ktheory |
| blocks 4–6 | REG_x29*, REGISTRATION_x30, PRED_x31…x35 | [nacht/BLOK4_5_6.md](writeup/code/study/prereg/nacht/BLOK4_5_6.md), [nacht/REVIEW_ANGLES.md](writeup/code/study/prereg/nacht/REVIEW_ANGLES.md), RESULTS_x30/x31/x34/x35, SUMMARY_x29_by_main.md | nacht/x29_cbands … x35_null |
| block 7 | PRED_x36_*.md (+ .sha256) | [nacht/BLOK7.md](writeup/code/study/prereg/nacht/BLOK7.md), [x36_distributie/RESULTS_x36.md](writeup/code/study/prereg/nacht/x36_distributie/RESULTS_x36.md) | x36_distributie, main_check/chk36.c |

Public summaries (Dutch):
- "Priemgetallen: wat we ontdekten" (18 Dec 2026): https://claude.ai/artifact/Bf1MEZ1KHa2Pebr8xWgBkp. Note: its W4b card swaps the two $\kappa(28)$ values (the source has predicted 2.70307, measured 2.70152).
- "Tien experimenten" (round 1, 10 Dec 2026): https://claude.ai/artifact/Tk38VuCQVZSKfF259qccy6

## 15. Loop of 20 December: the origin deficit without the model

Full account with all tables: [loop20dec/RESULTS_loop20dec.md](writeup/code/study/prereg/loop20dec/RESULTS_loop20dec.md). Own pipeline (`origin2.py`): $\Lambda$ on $[y+1, y+x]$, residual $E_W(h) = R(h) - \text{main term}$ conditioned on the residues mod 2310, no three- or four-point terms, $h \le x/2$.

1. *The raw residual energy cannot see the deficit.* $e = \sum E_W^2/D$ is 0.26–0.36 of the far value at the origin and climbs with $k = y/x$ (0.43–0.51 at $k = 1$, 0.80–0.86 at $k = 64$): the $1/\ln^2$ scaling of the off-diagonal terms. Extrapolating the shifted windows to the origin leaves −2.5 to +5.6 % of $D$ depending on the fit form. Resolution limit about 3 % of $D$.
2. *Count rigidity is not the mechanism.* Per-class counts mod 2310 are 6–9× more rigid than the independent model in every window; the profile is a slow $\ln k$ (0.115 at $k = 0$ to 0.176 at $k = 4096$), no step at $k = 2$; and class counts enter $E_W$ only at order $\ln y$ per $h$.
3. *Nested-octave smoothness* of $e$ ($j = 14..20$) is 1.2–3.3 % for prime families anchored anywhere, against a random-sieve median of 3.4 %; the origin (1.26 %) is not distinct from the anchors $2^{20}$ (1.24 %) and $2^{28}$ (1.28 %).
4. *A class ratio that looked like a fingerprint and is not.* Within a window, $r_p = v(p \mid h)/v(p \nmid h)$ (residual variance by class of $h$) cancels the weight scaling. Near the origin $r_3 = 0.865$–$0.870$ ($2^{18}$, $2^{20}$), far windows 0.94–1.00 (24 windows at $2^{20}$: $0.941 \pm 0.045$); the profile $k = 0, 1/8, 1/4, 1/2, 1$ rises monotonically (0.870, 0.889, 0.894, 0.903, 0.919 at $2^{18}$); $r_5$, $r_7$, $r_{11}$, $r_{13}$ behave the same way, the controls $r_4$ and $r_9$ (same $S(h)$) stay at 1. A blind test at $2^{22}$ ([REG_r3_2e22.md](writeup/code/study/prereg/loop20dec/REG_r3_2e22.md), sha256 70c8eeab…) failed its threshold clause (origin $r_3 = 0.907$ against $< 0.90$) and passed its three directional clauses (origin below all six far windows, 0.940–0.997). Then the random sieve showed the same ratios as a function of its depth: $r_3 = 0.79, 0.85, 0.87, 0.90, 0.90, 0.92, 0.91, 0.95, 0.94$ at $z = 64 \dots 16384$ ($1/\rho = 6.3 \dots 17.3$). The primes follow this density curve at every $k$, origin included (origin 0.865 against the null $0.895 \pm 0.019$ at the same $1/\rho = 11.2$; far 0.96 against 0.95). The profile in $k$ is the window's prime density, $1/\ln x$ near the origin and $1/\ln y$ far away.
5. *What stands.* A constraint: at the origin the class $3 \mid h$ is $-0.01 \pm 0.015$ in $r_3$ against the density-matched null (three octaves); a deficit of 1.2 % of $D$ concentrated in $3 \mid h$ would be −0.09. So the deficit is not concentrated in the classes $p \mid h$ for small $p$. A tool: $r_p$ reads a window's effective sieve depth $1/\rho$ to about ±1 from one window at $2^{20}$. Two controls fail for a known reason: constant weights give $r_3 = 1.43$ at the origin (density gradient $1/\ln n$ enters as an offset $\propto S(h)$); the pinned sieve with $z = x^{0.56}$ is the primes above $z$ and gives 1.38.
6. *Lesson.* A within-window ratio removes the weight scaling but not the density dependence of the higher-order terms; the comparison must be a null at matched density, and the registration should have named it. Directional clauses that a smooth density trend can satisfy are not a test of an origin effect.
7. *Random sieves as reference, and one mechanism killed by its sign.* No random sieve of finite depth reproduces the primes' residual energy (depth $n^{0.5}$: primes +8 %; depth $n^{0.5615}$, density matched: primes −20 % at the origin, −4.6 % far; thinned: −25 %, −4 %): the singular series is the renormalised infinite-depth limit and finite sieves carry Mertens' factor. The idea that the deficit is the redundancy of the primes above $\sqrt{x}$ in $[1, x]$ (no independent sieving there) is refuted by the sign: X35 cycle 3 has the cut-at-$z$ reference 0.4–0.6 % of $D$ above the full product, so leaving those primes out makes the deficit larger, and at equal density a deeper random sieve has less energy than a thinned shallow one. The deficit has the sign of more correlation than HL.

8. *A deterministic toy with the deficit (computed, three $x$).* The $z$-rough numbers in $[1, x]$ (every class pinned at 0; the primes are this with $z = \sqrt{n}$), with the Buchstab gradient removed by weights (Buchstab's $\omega$ and block densities agree to 1 %), have less four-point energy than translates and than the random-class sieve: −15, −18, −9 % at $z = 64, 128, 256$ ($x = 2^{20}$), −24, −23, −9 % at $z = 128, 256, 512$ ($x = 2^{22}$), −1 to −3 % at $z = \sqrt{x}$ (primes above $z$), 0 at $u = \ln x/\ln z \ge 3.2$ with $z = 32$. The shift profile is block 7's shape (intact to $k = 1/4$, gone by $k = 4$–$16$); the window centred on 0 has 1.8–1.9× the far energy (mirror symmetry). Not additive over primes: moving any single class off 0 removes the deficit, the single-prime responses sum to 11× the deficit, and moving $p = 13$, 17 or 19 alone puts the energy above the random mean. X35's pinned-sieve finding stands and is not a gradient artefact. *The mechanism is the mirror symmetry:* a two-class sieve with classes $\{a_p, -a_p\}$ (symmetric about 0, not multiplicatively closed) has 6–9 % less energy in $[1, x]$ than a random two-class sieve of equal density (5σ), while $\{0, a_p\}$ has none. The primes are symmetric about 0. The pairing sketch (two mirrored half-counts become one generic count) fails quantitatively: it predicts a 51–56 % deficit for 18 % measured, and the centred interval is 1.77× generic, not generic. Reformulation: every one- or two-class sieve pattern is mirror-symmetric about one point mod $P$, so random classes and far translates are the same pattern at a random distance from its symmetry point, and the whole effect is one function $e(y)$ of that distance (measured: $0.78 + 4.4t^2$ inside, −22 % to $x/4$ outside, generic by $4x$–$16x$). Cosets $n \equiv 1, 3 \pmod 4$, which have no symmetry point, keep 6–9 % of 19–22 %. In units of $D$ (the primes' $\varepsilon$ is 1.0–1.4 % of $D$) the toy deficit at $x = 2^{20}$ as a function of $z$ (45 primes, two weightings agreeing): 0.3 % of $D$ at $u = 3.4$, a maximum of 1.2–1.5 % of $D$ at $u = 2.6$–$2.9$, zero at $u = 2.31$; for $u < 2.3$ the result depends on the density normalisation (kink at $z^2$ inside the window) and at $u = 2$, where the pattern is the primes above $\sqrt{x}$, the value depends on the normalisation: 0.0–0.3 % of $D$ with $\Lambda$-type weights and no projection, 0.4–0.8 with block weights (biased: they divide by the primes' own block counts), 0.6–1.6 with smooth modes projected out (same result for the primes themselves: 0.63–1.49 at $2^{20}$, 0.63–1.11 at $2^{22}$). So the toy's deficit is established for $2.3 \le u \le 3.4$: its maximum is 1.4, 1.5, 2.0, 2.0 % of $D$ at $u \approx 2.6$–$2.9$ for $x = 2^{18}, 2^{20}, 2^{22}, 2^{23}$ (20–25 % of the sieve's own energy at every $x$ from $2^{16}$ on, so growing slowly with $x$ in units of $D$), robust in $W$ from 2 to 30030 and in the lag range $H = x/2 \dots x/16$, and mildly larger in the lags of large singular series (17 % in the smallest quartile of $S(h)$ to 27 % in the largest at $2^{20}$; a first reading of a strong lag-blind structure was a selection artefact of binning by a noisy variance estimate and is withdrawn); it needs every prime from 13 to about 61 pinned at once: pinning all primes but one gives an excess instead (+30 % at $2^{20}$, +108 % at $2^{22}$, gone by one to four window lengths; confirmed with the projection method; at fixed $u$ the excess minus one doubles per octave while the deficit is flat, so the excess is most likely a deterministic main-term bias of the near-symmetric anchor and the deficit the only fluctuation-type effect, 8q); at the primes' case $u = 2$ this pipeline gives 0–1.6 % of $D$, consistent with X34's 1.0–1.4 but not a measurement of it. Exact formula for the deficit: the off-diagonal part, at $y = 0$, of $\sum_h E_y(h)^2 = \sum_{m_1,m_2} e((m_1 - m_2)(y+1)/Q) M(m_1, m_2)$ over pair frequencies $m/Q$ (loop20dec 8g, 8l); computed on the periodic toy ($z = 13$, $X = 4096$) the identity holds, but the deficit is not concentrated at low frequencies: it has the same spectral spread as the energy itself (90 % needs $\lVert\varphi\rVert$ up to $50/X$), so the cluster picture is refuted and the mechanism is a coherence across the whole spectrum. A large but variable part of it (35–100 % in small toys at $z = 13$, $X = 1024$–$4096$; 63 % of the captured part at $z = 17$) is the interference of mirror pair frequencies $(\varphi, -\varphi)$, whose components are complex conjugates for an even pattern: $\Delta_{\mathrm{mirror}}(y) = 2\,\mathrm{Re} \sum_{m>0} e(2m(y+1)/Q) \sum_h V_m(h)^2$, a one-dimensional sum that is zero on average over $y$ and negative at the symmetry point. Proved and checked ($5 \cdot 10^{-13}$): $\sum_h V_m(h)^2 = e(m(X-1)/Q) R_m$ with $R_m \ge 0$, so $\Delta_{\mathrm{mirror}}(c) = 2 \sum_{m>0} R_m \cos(4\pi mc/Q)$ is a positive-definite function of the window centre $c$: maximal for the window centred on the symmetry point (the doubling), zero on average, negative on the ray $c = X/2$ (the first side lobe of a smoothed triangle). The rest, in near-anti-diagonal pairs, is uncharacterised.

Open question 1 is a finite computation: the energy $\sum E_W^2$ of the Möbius sum of lattices $1_{\gcd(n,P)=1} = \sum_{d\mid P} \mu(d) 1_{d\mid n}$ in a window starting at their common anchor, as a function on the torus of class vectors, at the all-zero point (coherent counting errors; the deficit is the sum of its non-trivial Fourier modes). Its $u = 2$ case is the primes' origin deficit. The deficit does not sit in the classes $3, 5, 7 \mid h$. Full tables: [loop20dec/RESULTS_loop20dec.md](writeup/code/study/prereg/loop20dec/RESULTS_loop20dec.md).
