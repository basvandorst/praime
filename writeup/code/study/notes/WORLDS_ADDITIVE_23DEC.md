# Lane E: is additive closure what singles out the integers among Beurling systems? (23 December 2026, evening)

Follows [PILOT_B.md](../pilots/worlds_23dec/PILOT_B.md). Labels: proved, computed, heuristic. Script: `closure.py` (scratch, copied to [pilots/worlds_23dec/closure.py](../pilots/worlds_23dec/closure.py)); run at $X = 10^5$, 400,000 random pairs per world.

## The question

The pilot showed that flat integers ($N_B(x) - Ax$ small) do not force the primes: the greedy worlds from a wrong seed have flat integers and zeros off the line. What extra principle singles out $\mathbb Z$? Hypothesis: additive closure ($\mathbb Z$ is a ring, a Beurling semigroup is only multiplicative).

## What is trivially true (proved)

If a Beurling semigroup $S \subset [1, \infty)$ contains 1, is closed under addition and has $N_S(x) \sim x$, then $S = \mathbb Z_{\ge 1}$: closure gives $\mathbb Z_{\ge 1} \subseteq S$, and the density leaves no room for more. So "additive closure plus density one" reconstructs the primes, but it does so by reconstructing the integers first: the content is zero. The question with content is quantitative: how much additive structure is needed, and does partial additive structure correlate with the position of the zeros?

## Measurement (computed)

Fraction of sums $s_i + s_j \le X$ that fall within $\varepsilon$ of an element of $S$ (products as control: 1.00000 in every world).

| world | integers | $\varepsilon = 10^{-9}$ | $10^{-3}$ | $10^{-2}$ | random baseline at $10^{-3}$ | Re of worst zero (pilot) |
|---|---|---|---|---|---|---|
| real primes, $(A, t) = (1, 1)$ | 100000 | 1.000 | 1.000 | 1.000 | 0.002 | 0.500 |
| odd numbers, $(1/2, 1/2)$ | 50000 | 0.000 | 0.000 | 0.000 | 0.001 | 0.500 |
| seed 2.1 | 100003 | 0.193 | 0.193 | 0.196 | 0.002 | 0.907 |
| $t = 0.99$ (first prime 1.99) | 100000 | 0.0002 | 0.0026 | 0.0205 | 0.002 | 0.545 |
| $t = 0.5$ (first prime 1.5) | 100012 | 0.063 | 0.064 | 0.067 | 0.002 | 0.919 |
| seed 2, 3.3 | 100000 | 0.339 | 0.339 | 0.340 | 0.002 | 0.802 |
| seed 2, 3, 5, 7, 11.5 | 100003 | 0.706 | 0.706 | 0.706 | 0.002 | 0.686 |

## Reading

1. The frozen expectation (wrong worlds at the random baseline) failed, for a reason that is a construction artefact, not number theory: with $A = 1$, $t = 1$ the greedy rule places every new prime on the lattice $n + t$, i.e. at an integer. A wrong-seed world is therefore the real integers coprime to the seed primes, times powers of the wrong seed. The sub-semigroup of integer elements is additively closed, and the closure fraction is just the square of its share: $0.193 \approx (0.44)^2$ for seed 2.1, $0.706 \approx (0.84)^2$ for seed $\{2, 3, 5, 7, 11.5\}$. Only the $t = 0.99$ world (lattice $n + 0.99$, no integer elements) is at the baseline.
2. The odd numbers are a Beurling system with zeros on the line and closure 0: additive closure is not necessary for RH-like behaviour; it is sufficient only with density one. Across the table, closure and the position of the worst zero are unrelated (0.193 with Re 0.907; 0.000 with Re 0.500; 0.706 with Re 0.686).
3. Conclusion: additive closure is not the discriminator in any useful sense. The "principle that reconstructs the primes" cannot be found in this family, because the family's only free parameters $(A, t)$ and the seed already fix $N_B(x) = \lfloor Ax + t\rfloor$-type lattices: the greedy rule with $(1, 1)$ is a restatement of $N(x) = \lfloor x \rfloor$.

## What this leaves open (heuristic)

The pilot's real finding stands: among systems with the same flat integer count, the position of the zeros is decided by the early generators (seed 2.1: Re 0.907; 997.5: Re 0.500). A principle that reconstructs the primes must therefore be a statement about the small primes, not about the integers' flatness. The classical form of that statement is the Euler product itself. We have no non-tautological candidate; the lane is closed with this obstruction.

## Rerun
```
cd writeup/code/study/pilots/worlds_23dec
(ulimit -v 1200000; timeout 900 nice ../../../../../.venv/bin/python3 closure.py 1e5)
```
Prints the table above and PASS/FAIL (the FAIL on the odd world is the frozen expectation failing, as read in point 2: sums of two odd numbers are even).
