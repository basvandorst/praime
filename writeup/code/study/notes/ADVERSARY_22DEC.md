# An adversary looks for the third layer: classifier and two-sample scan, real primes against two-layer surrogates (round 210, 22 Dec 2026)

Registration: [round210.txt](../../../data/study/preregister/round210.txt) (commit `fb810c23`). Code: [r210.py](../r210.py) (stages `predict`, `synth`, `run`), check [r210_check.py](../r210_check.py). Results: [r210_predict.json](../../../data/study/r210_predict.json), [r210_synth.json](../../../data/study/r210_synth.json), [r210.json](../../../data/study/r210.json), [r210_check.json](../../../data/study/r210_check.json).

Status: **no third-layer candidate at the stated power** (rule R5). R1–R7 pass; the decoy rule R0 failed in the first run on three leaks of $\ln n$ in the features, was repaired, and still fails in one clause (one scan feature at $4.6$ SE, the trend of $\ln n$ between the two ranges). Four registration slips, section 7. The power is $0.5\,\%$ in local pattern frequencies and $8\,\%$ in the number variance at scales $5\cdot10^3$–$10^4$; the known layer-1 difference between the primes and the surrogate is $1.3\cdot10^{-4}$ and is not tested.

## 1. The question

[TWOLAYERS_22DEC.md](TWOLAYERS_22DEC.md) (fact 2073) states that the statistics of the primes are carried by two layers, the sieve (Hardy–Littlewood) product measure for local patterns and the zeros for the macroscopic error, and round 199 found no third layer with four hand-picked statistics. Here the statistics are not picked by hand: synthetic sets ("fakes") carry the two layers as far as we know them, and a classifier and a plain two-sample scan over 178 features try to tell windows of real primes from windows of fakes on held-out ranges.

## 2. Design

**Ranges.** Real primes $R$ of $[10^9, 10^9 + 8\cdot10^7)$: $3{,}853{,}101$ primes. Train on offsets $[0, 4\cdot10^7)$, test on $T_1 = [4\cdot10^7, 6\cdot10^7)$ and $T_2 = [6\cdot10^7, 8\cdot10^7)$. Decoy $R'$: the real primes of $[1.1\cdot10^9, 1.1\cdot10^9 + 8\cdot10^7)$. About $3740$ windows per class and test range.

**Generators.** $D_z$ is the measured density of the $z$-rough numbers in the range (finding G1 below).

| | definition | carries |
|---|---|---|
| F0 | every $n$ with probability $1/\ln n$ (Cramér) | density |
| F1 | $100$-rough numbers, each kept with probability $1/(\ln n\, D_{100})$ | layer 1 to $z = 100$ |
| F2 | the same, $z = 1000$ | layer 1 to $z = 1000$ |
| F3 | F2 with the probability times $1 - n^{-1/2}\bigl(\tfrac12 + 2\sum_{k \le 40000}\cos(\gamma_k \ln n)\bigr)$ | layer 1 to $1000$ plus the density of the zeros, added |
| F4, F4b | in every block of $B = 1000$ integers the $k_j$ real primes are replaced by a uniform $k_j$-subset of the $1000$-rough numbers of the block (two independent draws) | layer 1 to $1000$; every count at scales $\ge B$ exactly |
| F4x | the same with $z = 100$, $B = 20000$ | positive control: the band $(100, 20000)$ is left to chance |
| F4y | the same with $z = 1000$, $B = 20000$ | exploratory |

The $40{,}000$ zeros ($\gamma \le 33190$) resolve the density down to the period $2\pi n/\gamma = 1.9\cdot10^5$ of the last zero (half-period $10^5$; $n/\gamma = 3\cdot10^4$).

*Why F4 and why $z = B$.* The number variance at scale $H$ needs the sieve primes up to about $H$: with the exact pair function $\mathfrak S_z(d)$ of the $z$-sieve (Theorem 1 of the two-layer note) the count variance of the thinned sieve model is

$$V_z(H) = H\rho - (H\rho)^2 + 2\rho^2 \sum_{d=1}^{H-1} (H - d)\,\mathfrak S_z(d), \qquad \rho = 1/\ln x ,$$

(proved for the model: the pair density of an independent thinning of the rough numbers is $\rho^2 \mathfrak S_z(d)$; computed below) and $V_z(H)/V_\infty(H) = 1.010, 1.049, 1.076, 1.24$ for $z = 1000$ at $H = 10^3, 5300, 10^4, 10^5$ ($1.087, 1.204, 1.266, 1.589$ for $z = 100$). A surrogate without a gap between the layers therefore needs $z \ge B$. With the block counts taken from the primes, every count over a union of blocks is exact, so the zeros are not needed in F4, and inside a block the uniform subset is the maximum-entropy choice given coprimality to the primes $\le z$. What F4 destroys: the action of the primes in $(1000, 31623)$ on configurations, and anything unknown inside a block beyond its count. $59.7\,\%$ of the members of F4 are primes (the density of the $1000$-rough numbers is $1.68/\ln n$).

*Departure from the brief.* The gap-preserving Metropolis shuffle was replaced, before registration, by this exact conditional draw: adjacent swaps mix a block only after $10^6$–$10^7$ steps and an unmixed chain has no defined law; the uniform subset also puts the gap law itself to the test.

**Features** per window of $W = 256$ consecutive gaps $g_i$ (final form, after the repairs of section 7):

* (a) local, 155: frequencies of $g = 1..60$ and $g > 60$; of pairs and triples of consecutive classes $g \bmod 3$; of the 36 pairs of consecutive gaps in $\{2, \ldots, 12\}$; of $g$ divisible by $10, 14, 30, 210$; of $g \bmod 30$; with $u' = g/\bar g$ (window mean): $\overline{u'^2}$, $\overline{u'^3}$, lag products $k = 1, 2, 3$, $\max u'$.
* (b) Fourier, 19: $|\mathrm{FFT}(u' - 1)|^2/W$ at frequencies $1..16$ and three band means.
* (c) raw: the 256 integer gaps.
* (d) counts, 4: the span of the window and the counts $N_H$ in $(m_0, m_0 + H]$, $H = 10^3, 10^4, 10^5$, centred by $H/\ln m_0$, scaled by $\sqrt{H/\ln m_0}$, with a uniform dither of one lattice step. In the combined set (a+b+dn) the span is left out.
* (e) leak set, separate: members with a prime factor $\le 13$, in $(13, 100]$, in $(100, 1000]$; fraction of odd gaps.

**Adversaries.** (i) Gradient boosting (`HistGradientBoostingClassifier`) and logistic regression on the features and their squares; AUC on $T_1$ and $T_2$; SE by a block bootstrap over position blocks of $2\cdot10^5$ shared by both classes. (ii) A plain scan: for every feature the difference of means and of variances between the classes over $T_1 + T_2$, $z$ from differences of position-block means (80 blocks of $5\cdot10^5$). (iii) In the check: Gaussian naive Bayes on 10 own features, and pooled $\chi^2$ tests of the gap tables.

## 3. Generator validation before registration (no real primes)

* **G1, an artefact caught.** The density of the $1000$-rough numbers near $10^9$ is $1.00503\,W(1000)$, not the Mertens product $W(1000) = \prod_{p \le 1000}(1 - 1/p)$ ($+0.62\,\%$ for $z = 3000$, $2\cdot10^{-5}$ for $z = 100$): with $u = \ln n/\ln z = 3$ the count of rough numbers follows Buchstab's function, $\omega(3)e^{\gamma} = \tfrac{1 + \ln 2}{3}e^\gamma = 1.0052$ (classical). The first F2, thinned by $1/(\ln n\,W(z))$, was $0.5\,\%$ too dense and a classifier on the counts separated F1 from it with AUC $0.60$–$0.62$. All generators use the measured density.
* **G2, the variance formula.** Palm count variances of the generators in units of $H/\ln x$, measured against $V_z(H)$: $z = 1000$: $0.607, 0.538, 0.507$ against $0.606, 0.526, 0.474$ ($H = 10^3, 10^4, 10^5$); $z = 3000$: $0.596, 0.509, 0.434$ against $0.601, 0.505, 0.435$; $z = 100$: $0.645, 0.622, 0.617$ against $0.652, 0.619, 0.606$. With the pair function cut at $10^5$ the formula gives $28.87, 235.4, 1836$ against Montgomery–Soundararajan's $\tfrac{H}{\ln^2 x}(\ln\tfrac xH + 1 - \gamma - \ln 2\pi) = 28.86, 235.2, 1817$. The variance is a small difference of terms of size $(H\rho)^2$: the uniform tail factor $\prod_{p > 10^5}(1 - (p-1)^{-2}) = 1 - 8\cdot10^{-7}$ is worth $(H\rho)^2 \cdot 8\cdot10^{-7} = 19$ at $H = 10^5$ (the $1\,\%$).
* **G3–G4, decoys.** F2 against a second F2: chance (16 readings, largest $1.8$ SE; scan: largest $|z| = 2.8, 2.9$ of 256). F2 against F1: (d) $0.539$–$0.555$ (single-feature prediction $0.539$), scan variances at $5.5$–$5.9$ SE. Pseudo-real PR ($z = 3000$ sieve model) against F4(PR): chance (largest $2.0$ SE; scan $2.4, 2.9$). PR against F4x(PR): classifier $0.505$–$0.528$, scan variance ratios $0.89, 0.88$ at $5.6$, $5.5$ SE.
* **G5, power ladder.** In F4(PR) two candidate subsets are drawn per block and the one with fewer selected pairs of adjacent rough numbers is taken with probability $(1 + \delta)/2$: the frequency of such pairs ($0.584$ per member) falls by $4.33, 2.14, 1.09\,\%$ for $\delta = 1, 0.5, 0.25$. Against plain F4: classifier AUC $0.66$, $0.57$, $0.518$–$0.533$; scan largest $|z| = 43.7, 22.9, 9.5$ (feature $\overline{u'^2}$).

(Numbers of G2–G5 are from the rerun with the final features; the registered values, with the first features, differ in the last digit only.)

## 4. Predictions (registered)

Single count feature, two centred normals with variances $V_f > V_r$: $\mathrm{AUC}(|N_H|) = \tfrac2\pi \arctan\sqrt{V_f/V_r}$ (proved for normals: the ratio of two independent centred normals is Cauchy). Variances at $x = 1.04\cdot10^9$: real $28.87, 235.4, 1836$; Poisson $45.8, 458, 4584$; $z = 100$: $31.39, 298.1, 2918$; $z = 1000$: $29.16, 253.3, 2281$; the modulation of the first $40{,}000$ zeros alone $17.9$ at $10^4$ and $1345$ at $10^5$, that is $73\,\%$ of the real variance at $10^5$.

**F3 is predicted to be worse than F2.** The brief expected the zeros to repair part of the variance defect of F2. They cannot: in F3 the Poisson thinning noise of the sieve model ($2281$ at $H = 10^5$) and the modulation ($1345$) add to $3626$, while in the primes the modulation is itself $73\,\%$ of the whole variance $1836$. The two layers are not independent sources that add; at resolved scales the sieve model's thinning noise is not there. This is the reason for F4.

## 5. Results

Gradient boosting, AUC on $T_1$ / $T_2$ (largest bootstrap SE of the two in brackets); last column: the largest $|\mathrm{AUC} - 0.5|/\mathrm{SE}$ over all 20 readings (5 sets, 2 classifiers, 2 ranges).

| real against | a | b | c | d | a+b+dn | largest $\mid z\mid$ of 20 |
|---|---|---|---|---|---|---|
| $R'$ (decoy) | 0.507 / 0.508 (0.006) | 0.498 / 0.507 (0.007) | 0.492 / 0.504 (0.007) | 0.505 / 0.496 (0.017) | 0.507 / 0.500 (0.013) | 1.8 |
| F0 | 1.000 / 1.000 | 0.915 / 0.913 (0.003) | 1.000 / 1.000 | 0.714 / 0.717 (0.013) | 1.000 / 1.000 | – |
| F1 | 0.515 / 0.505 (0.007) | 0.514 / 0.527 (0.007) | 0.516 / 0.500 (0.007) | 0.559 / 0.573 (0.018) | 0.560 / 0.572 (0.015) | 5.0 |
| F2 | 0.504 / 0.497 (0.007) | 0.497 / 0.512 (0.007) | 0.490 / 0.500 (0.008) | 0.503 / 0.538 (0.014) | 0.500 / 0.529 (0.013) | 2.8 |
| F3 | 0.508 / 0.499 (0.008) | 0.510 / 0.507 (0.007) | 0.498 / 0.507 (0.007) | 0.605 / 0.618 (0.016) | 0.601 / 0.610 (0.016) | 7.8 |
| **F4** | 0.487 / 0.498 (0.007) | 0.505 / 0.505 (0.007) | 0.508 / 0.499 (0.006) | 0.512 / 0.494 (0.006) | 0.496 / 0.497 (0.007) | **2.0** |
| **F4b** | 0.498 / 0.498 (0.009) | 0.502 / 0.515 (0.006) | 0.508 / 0.499 (0.007) | 0.495 / 0.504 (0.005) | 0.505 / 0.503 (0.006) | **2.5** |
| F4x (control) | 0.506 / 0.501 (0.007) | 0.514 / 0.529 (0.006) | 0.502 / 0.502 (0.006) | 0.512 / 0.515 (0.007) | 0.514 / 0.526 (0.006) | 5.6 |
| F4y | 0.507 / 0.494 (0.006) | 0.511 / 0.507 (0.007) | 0.516 / 0.505 (0.007) | 0.506 / 0.491 (0.006) | 0.514 / 0.489 (0.007) | 2.4 |
| F4 against F4b | 0.491 / 0.503 | 0.506 / 0.506 | | 0.496 / 0.497 | 0.507 / 0.512 | 1.9 |

Leak set (e): AUC $1.000$ for F0 and F1; identically constant, AUC $0.5$ exactly, for $R'$, F2, F3, F4.

Single count features, $1 - \mathrm{AUC}$ of $|x - \text{median}|$ on $T_1$ / $T_2$, against the prediction:

| real against | $N_{10^3}$ | $N_{10^4}$ | $N_{10^5}$ | span |
|---|---|---|---|---|
| F0 | 0.575 / 0.569 (0.573) | 0.590 / 0.601 (0.604) | 0.645 / 0.644 (0.641) | 0.592 / 0.599 (0.595) |
| F1 | 0.509 / 0.502 (0.513) | 0.533 / 0.540 (0.537) | 0.541 / 0.569 (0.573) | 0.532 / 0.533 (0.530) |
| F2 | 0.503 / 0.493 (0.502) | 0.498 / 0.513 (0.512) | 0.489 / 0.554 (0.534) | 0.504 / 0.512 (0.508) |
| F3 | 0.498 / 0.503 (0.502) | 0.519 / 0.530 (0.523) | 0.609 / 0.633 (0.606) | 0.516 / 0.517 (0.508) |
| F4 | 0.507 / 0.497 | 0.499 / 0.502 | 0.501 / 0.501 | 0.505 / 0.499 |

Scan over $T_1 + T_2$ (128 features with non-zero variance, mean and variance: 256 readings; null calibration $2.4$–$2.9$):

| real against | largest $\mid z\mid$ mean / variance | readings above 3 | variance ratio real/fake: span, $N_{10^3}$, $N_{10^4}$, $N_{10^5}$ (its $z$) |
|---|---|---|---|
| $R'$ | 4.6 / 2.7 | 1 | 0.99, 1.00, 0.98, 1.00 |
| F0 | 357 / 52 | 246 | 0.55, 0.63, 0.52, 0.42 ($-23, -21, -24, -11$) |
| F1 | 5.2 / 7.9 | 8 | 0.83, 0.96, 0.79, 0.70 ($-7.6, -1.8, -7.9, -4.4$) |
| F2 | 2.2 / 3.3 | 1 | 0.96, 1.00, 0.96, 0.91 ($-1.7, +0.2, -1.7, -1.2$) |
| F3 | 3.3 / 10.5 | 5 | 0.91, 1.00, 0.85, 0.45 ($-5.4, -0.1, -7.0, -10.5$) |
| **F4** | **2.6 / 2.2** | **0** | 1.00, 1.00, 1.00, 1.00 |
| **F4b** | **2.8 / 2.9** | **0** | 0.99, 1.00, 1.00, 1.00 |
| F4x | 5.0 / 5.3 | 6 | 0.89, 0.95, 0.89, 0.99 ($-5.3, -2.1, -4.8, -0.8$) |
| F4y | 2.3 / 2.3 | 0 | 0.97, 1.00, 0.97, 1.00 |

Rule outcomes:

| rule | outcome |
|---|---|
| R0 decoy | classifier clause: pass after the repairs (20 readings, largest $1.8$ SE); failed before them (section 7). Scan clause: **fail**, one feature (frequency of gaps $> 60$) at $-4.6$ ($-4.6$ on $T_1$, $-2.1$ on $T_2$): the fraction is $0.03719$ in $R$ and $0.03799$ in $R'$, $+2.2 \pm 0.4\,\%$, against $+1.5\,\%$ from the trend of $\ln n$ ($d\ln P = (-\ln P)\,d\lambda/\lambda$ for a tail $P = e^{-a/\lambda}$, $\lambda$ larger by $0.46\,\%$). A property of the decoy's distance, not a leak; the fake rows compare sets in the same range. |
| R1 F0 | pass: (a), (e) $1.000$; (b) $0.913$–$0.920$ (with the first form of (b): $0.84$–$0.86$, below the registered $0.90$, slip 3); the four single features within $0.014$ of the prediction |
| R2 F1 | pass: (e) $1.000$; single features within $0.032$; scan variances $N_{10^4}$ $-7.9$, $N_{10^5}$ $-4.4$; set (a) $\le 0.515$ |
| R3 F2 | pass: (e) constant; single features within $0.045$ (the limit, at $N_{10^5}$ on $T_1$); variance ratios $0.955$ and $0.910$ inside the registered intervals; (a), (b) within $2.5$ SE |
| R4 F3 | pass: $N_{10^5}$ single feature $0.609$ / $0.633$ (predicted $0.606$), above F2 on both ranges; (d) classifier $0.605$ / $0.618$ against $0.503$ / $0.538$ for F2 |
| R5 F4 | **no candidate**: no reading above $2.5$ SE in 40; scan: no feature above $2.9$ in 512 readings |
| R6 F4x | pass: variance of span and $N_{10^4}$ smaller in the primes at $5.3$ and $4.8$ SE (ratios $0.890$, $0.888$) |
| R7 F4 against F4b | pass: largest $1.9$ SE; scan $2.4$ / $2.8$ |

## 6. Reading

Every separation found has a layer:

* **F0** (everything): layer 1 at the primes $2, 3, 5$ (gap residues) and the Poisson number variance. Known.
* **F1** (counts and low Fourier modes, AUC $0.56$–$0.58$): the number variance at scales above $z = 100$, i.e. the sieve primes in $(100, H]$ that the model lacks. Layer 1. The local set (a) does not separate F1 from the primes: the gap law of the primes at $10^9$ is the sieve to $100$ to within the window power, as the truncated singular series says ($\sum_{p > 100}(p-1)^{-2} = 1.8\cdot10^{-3}$).
* **F2** (weak, counts at $10^5$): the same with $z = 1000$; predicted ratio $0.805$, measured $0.91 \pm 0.08$ on the test ranges ($0.81$ over the whole range). Layer 1 beyond $z$.
* **F3** (counts at $10^5$, AUC $0.61$–$0.63$): the added thinning noise, as predicted. The variance at $H = 10^5$ is $1971 \pm 99$ for the primes, $2191 \pm 110$ for F2, $4214 \pm 211$ for F3 (stationary grid of the check; registered $1836$, $2281$, $3626$). Not a third layer: a wrong way of joining the two.
* **F4x** (span, $N_{10^4}$, low Fourier modes): the band $(100, 20000)$ left open, variance ratio $1.12$–$1.14$ (block-aligned prediction $1.07$–$1.11$). Layer 1; the control shows that the method sees an open band.
* **F4, F4b**: nothing. The primes are not told from a set that knows only coprimality to the primes $\le 1000$ and the number of primes in each block of $1000$. The check agrees: naive Bayes $0.506$ / $0.498$ and $0.510$ / $0.503$ ($\pm 0.007$); pooled $\chi^2$ on the $1.92\cdot10^6$ held-out gaps: gap histogram $90.4$ on 88 degrees of freedom ($p = 0.41$), pairs of classes mod 6: $1.2$ on 6 ($p = 0.98$), pairs of consecutive gaps: $258$ on 314 ($p = 0.99$); the same for F4b ($p = 0.51, 0.93, 1.00$); half-block variances $15.29$ (primes), $15.37$, $15.21$ (F4, F4b), $15.24$ (Hardy–Littlewood).

**Power statement.** From the planted ladder (G5) and the controls: the classifier reaches $4$ SE ($\mathrm{AUC} - 0.5 = 0.026$) for a planted change of about $1.1$–$1.5\,\%$ in a pair frequency of order $0.6$; the scan reaches $|z| = 4$ for $0.46\,\%$; in the variance channel a ratio of $0.92$ at scales $5\cdot10^3$–$10^4$ is seen at $4$ SE, and $0.75$ at $10^5$ gives $3.4$ SE. The relative SE of a single gap frequency between two samples is $0.4\,\%$ ($g = 2$). So the result reads: **between the sieve to $1000$ and the counts of blocks of $1000$ there is no structure in the gaps of the primes near $10^9$ at $0.5\,\%$ in local pattern frequencies and $8\,\%$ in the variance at $5\cdot10^3$–$10^4$.** The known layer-1 difference inside a window, $\sum_{p > 1000}(p-1)^{-2} = 1.3\cdot10^{-4}$, is a factor $35$ below the scan. The test does not reach it, and it does not probe correlations at distances above $1000$ other than through counts (the multiples of the primes $p > 1000$, relative size $1/(p-2)$).

**What the adversary is worth.** The per-window classifier is the weaker instrument: it cannot add evidence across windows, so a variance ratio of $0.8$ gives an AUC of only $0.53$, while the pooled scan sees the same ratio at $5$–$8$ SE. The classifier's use was a different one: it found the artefacts (the Buchstab density of the first F2; three ways in which the features read $\ln n$).

## 7. Registration slips

1. **R0 failed in the first run** (all rows were printed in the same run, so the F4 rows were seen before the repair; they were at chance before and after: largest $2.0$ SE in 40). Three leaks of $\ln n$ between the ranges, each found by the decoy: (i) the raw sequence $g/\ln n$ lies on a lattice that depends on $\ln n$, a tree separates the ranges by it (AUC $0.988$); repaired by using the integer gaps. (ii) Integer counts minus $H/\ln n$ lie on such a lattice too (AUC $0.515$ / $0.529$); repaired by a dither of one lattice step. (iii) The histogram of (a) gives moments of the gaps in integers, the span and the spectrum of $g/\ln n$ give them in units of $\ln n$; the pair is a linear read-out of $\ln n$ (logistic AUC $0.90$, and $0.69$ after the span was removed); repaired by leaving the span out of the combined set and taking the spectrum of $g/\bar g$. Two reruns. These leaks do not act on the fake rows (same range in both classes), and the first-run fake rows agree with the final ones.
2. **R0 scan clause still fails** (gaps $> 60$, $-4.6$): the trend of $\ln n$ over the distance $10^8$; not repaired. A decoy at a smaller distance would be the fix.
3. **R1 (b)**: the registered bound AUC $\ge 0.90$ for F0 on the Fourier set was a guess; with the registered features it was $0.84$–$0.86$, with the repaired features $0.913$–$0.920$.
4. The script changed after registration (md5 `0c87f4d1...` to `ebbeb278...`): the repairs above, the attribution table (now over a, b, d), and memory reductions (float32 in the logistic model). Generators, seeds, ranges and rules are unchanged. The check script had two bugs of its own at its first run (a cut of the pair function at $10^4$ instead of $10^5$; a constant feature that switched the naive Bayes off), both corrected.

Also: the registration counts 178 scan features; 128 have non-zero variance in both classes (odd gaps and the like are constant). The F3 variance at $10^5$ came out $2.8$ SE above the registered sum ($4214 \pm 211$ against $3626$).

## 8. What is classical, what is ours

* Classical: the Cramér and Cramér–Granville models; Buchstab's function and the failure of the Mertens density at fixed $u$; the Hardy–Littlewood pair function; Montgomery–Soundararajan's variance; classifier two-sample tests (Friedman 2003; Lopez-Paz and Oquab 2017); surrogate data with constraints (Theiler et al. 1992; Schreiber and Schmitz 2000).
* Ours (no prior-art search was run for this round; status "ours, prior art not checked"): the conditional sieve surrogate F4 as the object "both layers and nothing else"; the registered prediction, confirmed, that adding the zeros' density to the sieve model makes it worse; the power ladder by a planted pair interaction on the rough numbers.

## 9. Lessons

* Two layers do not add. A generator that multiplies the sieve thinning by the zeros' density has the variances of both; the primes have one variance, and at $H = 10^5$ the first $40{,}000$ zeros already carry $73\,\%$ of it. A two-layer surrogate must condition (counts given), not modulate.
* The number variance at scale $H$ needs the sieve up to $H$, and it is a difference of terms of size $(H\rho)^2$: a uniform factor $1 - 10^{-5}$ in the pair function moves it by $1\,\%$ at $H = 10^4$.
* Thin by the measured density of the rough numbers, never by the Mertens product: at $u = 3$ the two differ by $0.5\,\%$ and a classifier finds it at once.
* A real-against-real decoy at another height finds every feature that mixes integer units with units of $\ln n$. Keep all features of one set in one unit, and dither integer quantities before centring.
* A per-window classifier is a detector of artefacts and of strong local effects; for variance-type and small effects the pooled scan over the same features is $3$–$5$ times sharper.

## 10. Reproduce

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
(ulimit -v 900000; python3 writeup/code/study/r210.py predict)   # 10 s
(ulimit -v 900000; python3 writeup/code/study/r210.py synth)     # 40 s
(ulimit -v 900000; python3 writeup/code/study/r210.py run)       # 95 s, writes R210_TMP/members.npz (53 MB)
(ulimit -v 900000; python3 writeup/code/study/r210_check.py)     # 50 s, ALL PASS (54 checks)
```
