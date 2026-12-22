# Round 176: do the four last-digit loops have a cadence of their own?

**In short.** Split the primes into four "loops" by last digit (1, 3, 7, 9) and ask whether the gap from a prime ending in $a$ to the next prime, ending in $b$, has a shape that depends on the pair $(a, b)$ beyond the obvious constraint $D \equiv b - a \pmod{10}$. Pre-registered ([round176.txt](../../../data/study/preregister/round176.txt)), two frozen predictions, nothing fitted. At $10^9$ (4.8 million gaps, $D \le 240$) and out of sample at $10^{12}$ (72.4 million gaps, $D \le 320$) the pair-blind model fails on all 16 pairs (262 and 1744 standard deviations in total), while the Hardy–Littlewood law per residue class (round 47's conditioned expansion, split by $p \bmod 10$) passes on all 16 pairs at both scales ($\chi^2$ 380 on 368 and 501 on 496 degrees of freedom, largest cell $|z|$ 3.64 and 3.18). So yes: each pair of loops has its own cadence, and it is the Hardy–Littlewood one. Nothing is left over at this precision. Status: computed (the law is a conjecture-based prediction; the test is exact counting).

## The question

Bas, 22 Dec 2026: we treat the primes as one sequence with one rhythm; what if the classes ending in 3, 7, … each run their own parallel sequence with its own logic? Round 85 had already shown that the *transition table* $P(b \mid a)$ of last digits is the Lemke Oliver–Soundararajan bias and follows from the Hardy–Littlewood law. That table sums over the gap $D$. Here the full conditional gap distribution per pair is tested:

$$P(p_{n+1} - p_n = D \mid p_n \equiv a, \; p_{n+1} \equiv b \pmod{10}), \qquad D \le D_{\max}.$$

## The two predictions (frozen before counting)

- **H0, pair-blind.** The pair only fixes $D \bmod 10$. Pairs with the same $b - a \bmod 10$ (for example $1 \to 3$ and $7 \to 9$, both $D \equiv 2$) have identical shapes: $P_0(D \mid a \to b) \propto N(D)$, the overall count of the gap $D$ in the same window.
- **H1, Hardy–Littlewood per class.** Round 47's conditioned expansion ($y = 13$, order 2, $\lambda = \ln$ of the window middle) gives the gap law in each class $a \bmod 30030$; summed over the classes with last digit $a$ it gives $L(D \mid a)$, and $P_1(D \mid a \to b) \propto L(D \mid a)$ on $D \equiv b - a$. This is the same object as round 85's $k = 1$ entries before the sum over $D$. No parameter.

Pass rule per pair: Pearson $\chi^2$ within $3\sqrt{2\,\mathrm{df}}$ of df, every cell $|z| < 4$.

## Results

Code [r176.py](../r176.py) → [r176_1e9.json](../../../data/study/r176_1e9.json), [r176_1e12.json](../../../data/study/r176_1e12.json); independent check [r176_check.py](../r176_check.py).

| window | gaps counted | H1: total $\chi^2$ / df | H1 pairs passing | H1 largest $\lvert z \rvert$ | H0: total $\chi^2$ / df | H0 pairs passing | H0 largest $\lvert z \rvert$ |
|---|---|---|---|---|---|---|---|
| $[10^9, 1.1 \cdot 10^9)$, $D \le 240$ | 4,814,932 | 380.0 / 368 (+0.4σ) | 16 / 16 | 3.64 | 7303 / 352 (+262σ) | 0 / 16 | 25.3 |
| $[10^{12}, 1.002 \cdot 10^{12})$, $D \le 320$ | 72,380,935 | 500.9 / 496 (+0.2σ) | 16 / 16 | 3.18 | 55,427 / 496 (+1744σ) | 0 / 16 | 62.8 |

Per pair at $10^{12}$ (H1 $\chi^2$ on 31 df): 29.6, 21.7, 23.6, 32.7, 30.3, 26.0, 45.2, 33.2, 34.8, 36.5, 37.3, 23.3, 24.4, 33.1, 37.5, 31.7 for the pairs in the order $1\to1, 1\to3, 1\to7, 1\to9, 3\to1, \dots, 9\to9$; the worst, $3 \to 7$ at 45.2, is 1.8σ above its mean. H0 at $10^{12}$ ranges from 602 ($1 \to 7$) to 7112 ($3 \to 7$); the repeats ($a \to a$) are all above 6800. (H0 at $10^9$ has 352 degrees of freedom because five gap values between 212 and 240 did not occur in the window, so their cells are empty under H0.) Small cells, found by the referee: at $10^9$, 93 of the 384 H1 cells have expected counts below 5 (gaps above about 180), where Pearson's approximation is rough; on the cells with expectation at least 5 the H1 $\chi^2$ is 271.4 on 275 degrees of freedom (at $10^{12}$: 21 small cells, 469.8 on 475), and the largest cells by $\lvert z \rvert$ (3.64 at $7 \to 3$, $D = 146$, expectation 31; 3.18 at $9 \to 1$, $D = 302$, expectation 5) are not among the empty ones. The pass stands either way.

Reading R3 of the registration applies: H1 passes, H0 fails, so the classes do have a cadence of their own and it is explained by the Hardy–Littlewood law.

## Why the pairs differ: the mod-5 structure of the interior

For a prime ending in $a$, the interior offsets $i$ with $a + i \equiv 0 \pmod 5$ can never be prime, so they do not compete with the gap $D$. Which offsets are killed depends on $a$: after a 3 the offsets $2, 12, 22, \dots$ are dead, after a 7 the offsets $8, 18, 28, \dots$. A gap whose interior is sparser in rough points for the class $a$ is more frequent after a prime of that class; and because the test is within a pair, the sign of a single cell is relative to the other gaps of the same pair (the largest cell at $10^9$: after a 3 the gap 4 is 6.3 % *less* frequent among $D \equiv 4$ than pair-blind says, $z = 20.8$, because the gaps 14, 24, … gain more). The conditioned expansion carries this exactly for all primes up to 13 and the weak correlations of the larger primes to second order; that is what passes. The effect fades like $1/\ln x$ (the shares at $10^{12}$ are closer to pair-blind than at $10^9$, as Lemke Oliver and Soundararajan's expansion says), but the count grows faster, so the rejection of H0 sharpens with $x$.

## What is new here, what is not

Not new: that the residues of consecutive primes are biased and that Hardy–Littlewood explains the bias ([Lemke Oliver–Soundararajan 2016](https://arxiv.org/abs/1603.03720)); the per-class gap law (round 47, in substance their conditioning). New as far as this archive and a search of the pages show: the full conditional gap *distribution* per last-digit pair tested cell by cell against the finite-$\lambda$ law (896 cells at two scales, nothing fitted), and the explicit pair-blind null. The question "does each loop have its own cadence" has the answer: yes, and the cadence of the pair $(a, b)$ is set by which interior offsets the small primes kill for the class $a$, which Hardy–Littlewood turns into the exact shape.

## Validation

[r176_check.py](../r176_check.py): (1) recounts the gaps per last digit in a sub-window of $5 \cdot 10^6$ at each scale with `sympy.primerange` and plain integers and finds the sieve's counts cell for cell (271 cells at $10^9$, 345 at $10^{12}$); (2) recomputes all 32 $\chi^2$ values per scale from the stored counts and law table in plain Python (largest difference $2 \cdot 10^{-12}$); (3) lists the cells that drive the H0 failure with the offsets killed by 5.

Open: the same test for the $k$-th neighbour ($k = 2, 3$) per pair, and the loop's own gap law (the distance between consecutive primes *of the same class*, skipping the other loops), which is round 177.
