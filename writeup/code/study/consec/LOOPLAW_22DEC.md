# Round 177: the loop's own gap law

**In short.** Take only the primes ending in $a$ as a sequence of its own and look at the distance $D$ between consecutive members (a multiple of 10; the other three loops are skipped). Pre-registered ([round177.txt](../../../data/study/preregister/round177.txt)), nothing fitted. Three findings. (1) Each loop has a gap law of its own, with jumping champions 30 and 60 where the primes have 6 and 30; the crude Gallagher-type law (density and pair correlation only) misses it by 37 to 96 standard deviations per cell. (2) Round 47's conditioned Hardy–Littlewood expansion with the interior restricted to the loop reproduces the law in every cell: $\chi^2$ 52, 57, 53, 41 on 59 degrees of freedom at $10^9$ (1.2 million gaps per loop) and 78, 63, 81, 62 on 79 at $10^{12}$ (18.1 million per loop), largest cell $\lvert z \rvert$ 3.28. (3) The four loops have exactly the same own law. That is a consequence of the construction (stated before the count): the interior points $a + 10j$ are coprime to 2 and 5 for every $a$, and the classes modulo $3 \cdot 7 \cdot 11 \cdot 13$ are uniform within each last digit, so the averaged law cannot depend on $a$. The model-free homogeneity test agrees: $\chi^2$ 151 on 177 and 207 on 237 degrees of freedom. So: the loops differ pairwise in their cross gaps (round 176) but each loop alone runs the same cadence. Status: computed; the homogeneity statement is proved within the Hardy–Littlewood model.

## Question and predictions

Bas, 22 Dec 2026: do the parallel loops of the primes have a logic of their own? Round 176 answered it for the gaps *between* loops. Here each loop is read alone: $D = $ distance to the next prime of the same last digit.

- **H0, crude.** $P_0(D) \propto \mathfrak S(\{0, D\}) \, e^{-D/(4\lambda)}$ on $D = 10, 20, \dots, D_{\max}$, with $\mathfrak S$ the Hardy–Littlewood pair singular series and $\lambda = \ln$ of the window middle. Density and pair correlation right, no interior structure.
- **H1, conditioned expansion restricted to the loop.** r47's construction with the interior points $10, 20, \dots, D - 10$ only (the competitors are the primes of the same class), the 5,760 classes modulo 30030 averaged exactly, order 2, $y = 13$.
- **Consequence of H1, written down before the count:** $P_1(D \mid a)$ is the same for $a = 1, 3, 7, 9$ (the code confirms it to $2 \cdot 10^{-16}$).

Readings: R1 H1 per loop ($\chi^2$ within $3\sqrt{2\,\mathrm{df}}$ of df, cells $\lvert z \rvert < 4$); R2 homogeneity of the $4 \times$ cells table, model-free; R3 H0 for comparison.

## Results

Code [r177.py](../r177.py) → [r177_1e9.json](../../../data/study/r177_1e9.json), [r177_1e12.json](../../../data/study/r177_1e12.json); check [r177_check.py](../r177_check.py).

| window | gaps per loop | R1: H1 $\chi^2$ / df, loops 1, 3, 7, 9 | largest $\lvert z \rvert$ | R2: homogeneity $\chi^2$ / df | R3: H0 $\chi^2$ / df (loop 1) | R3 largest $\lvert z \rvert$ |
|---|---|---|---|---|---|---|
| $[10^9, 1.1\cdot10^9)$, $D \le 600$ | 1,203,302 to 1,203,819 | 51.8, 57.2, 52.8, 41.3 / 59 | 2.54 | 150.6 / 177 ($-1.4\sigma$) | 18,343 / 59 | 38.6 |
| $[10^{12}, 1.002\cdot10^{12})$, $D \le 800$ | 18,089,085 to 18,091,908 | 77.9, 63.4, 80.7, 61.8 / 79 | 3.28 | 206.9 / 237 ($-1.4\sigma$) | 166,819 / 79 | 95.9 |

All three readings as registered: R1 passes in every loop at both scales, R2 passes, R3 fails. Outcome row one of the registration: each loop has its own gap law, it is the H1 shape, and it is the same law for all four.

The cadence in numbers (loop 1 at $10^9$, shares of $D \le 600$; law / data / crude):

| $D$ | 10 | 20 | 30 | 40 | 50 | 60 | 70 | 80 | 90 |
|---|---|---|---|---|---|---|---|---|---|
| H1 | 0.0848 | 0.0848 | 0.1430 | 0.0601 | 0.0601 | 0.1007 | 0.0490 | 0.0420 | 0.0671 |
| data | 0.0848 | 0.0847 | 0.1435 | 0.0600 | 0.0599 | 0.1010 | 0.0490 | 0.0419 | 0.0672 |
| H0 | 0.0855 | 0.0758 | 0.1344 | 0.0596 | 0.0528 | 0.0937 | 0.0498 | 0.0368 | 0.0653 |

The loop's pattern is 30-periodic (the primes' is 6-periodic): 10 and 20 are equal, 30 is the champion, 40 and 50 are equal, 60 is the second peak. The crude law has the right singular series but not the equality of 10 and 20 (it gives 0.0855 against 0.0758): within the loop, a gap of 20 has one interior point (at 10) that is prime with the same chance in either case, and the conditioned expansion knows that exactly one of $c + 10$, $c + 20$ is divisible by 3 for every class $c$, which the crude law does not.

## Why the four loops are interchangeable (proved within the model)

For the pattern "prime in class $a$ at 0, prime at $D$, no prime at $a + 10 j$ in between", every local factor at a prime $q \nmid 10$ is an average over the classes of $a$ modulo $q$, uniform because $a \bmod 10$ and $a \bmod q$ are independent (Chinese remainder theorem); the factors at 2 and 5 are the same for every $a$ since all points of the pattern are $\equiv a \pmod{10}$. Hence the Hardy–Littlewood prediction for the within-loop gap statistics does not depend on $a$, at every order of the expansion. The same argument holds for loops modulo any $q$: within a class, the gap law of consecutive class members is the same in every class. (Between classes it is not, round 176.) Prior art, found by the referee after the round: gaps between successive primes in one residue class are the subject of Kourbatov ([arXiv:1610.03340](https://arxiv.org/abs/1610.03340), [arXiv:2002.02115](https://arxiv.org/abs/2002.02115)) and Kourbatov–Wolf, *Predicting maximal gaps in sets of primes*, Mathematics 7 (2019) 400 ([arXiv:1901.03785](https://arxiv.org/abs/1901.03785)), who give the average gap $\varphi(q)\ln x$, a Hardy–Littlewood-type form for the counts per gap size with a generalised totient, and the maximal gaps; their object is the same as round 177's loop. Read afterwards (the ar5iv text of 1901.03785, first part verbatim): their counting function tau_{q,r}(d, x) of gaps of size d between successive primes in class r mod q is given the empirical form P_q(d) B_q(x) exp(-d A_q(x)) (their eq. 22), an oscillating singular-series-type factor times an exponential whose rate follows from the two sum rules (count and total length), so in substance round 177's crude law H0 with the amplitude and rate fitted; the classes r are pooled and no statement that the distribution is the same for every r is made; no interior conditioning, no information quantities. What stays ours: the cell-by-cell test against the conditioned expansion (order 2, classes mod 30030 averaged exactly) at two scales, the homogeneity statement across classes and its proof, and the constants of rounds 178–182. Lemke Oliver–Soundararajan treat consecutive primes of the full sequence.

## Validation

[r177_check.py](../r177_check.py): (1) sympy recount of a $5\cdot10^6$ sub-window at each scale, cell for cell equal to the sieve (236 and 314 cells); (2) all nine $\chi^2$ values per scale recomputed in plain Python, difference 0; (3) the law weight of $D = 30$ recomputed by direct inclusion–exclusion over the 5,760 classes, equal to the stored order-2 value in every loop (205.924 at $10^9$, 161.922 at $10^{12}$); (4) the shares table above.

Open: the within-loop law at order 2 passes with 18 million gaps per loop; the third order was not computed. The $k$-th neighbour version per pair (round 178) and the information between consecutive loop gaps are not done.
