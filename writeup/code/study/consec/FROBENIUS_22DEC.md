# Round 187: the Frobenius of an elliptic curve does not know where the prime stands

**In short.** Round 186 with a second non-abelian source. For $E = $ 11a1 ($y^2 + y = x^3 - x^2 - 10x - 20$) and primes with $\left(\frac{-11}{p}\right) = +1$ the Frobenius in the $S_3$ field $\mathbb{Q}(E[2])$ lies in $A_3$, and $a_p$ is even exactly when it is the identity, one third of the time, decided by no congruence. The continuous label is the Sato–Tate value $c(p) = a_p / (2\sqrt p)$. Registered before the count ([round187.txt](../../../data/study/preregister/round187.txt)): both are independent of the prime's position. In $[10^9, 1.1\cdot10^9)$ all six readings pass: consecutive primes carry the even label together as independence says ($z = +0.07$ on 1.13 million pairs), the mean gap after an even-$a_p$ prime is the same ($z = -0.41$), the even set's gap law is a Bernoulli($1/3$) thinning ($\chi^2$ 119.5 on 124, inside 20 thinnings), the Sato–Tate value is uncorrelated with the gap after ($z = -0.22$) and before ($z = -2.00$) the prime and with the next prime's value ($z = +1.21$), and the first members of twin pairs have the Sato–Tate mean of all primes ($z = +0.46$). The congruence control $\left(\frac{-11}{p}\right) = +1$ fails by 77 standard deviations on the pair reading and by 39 on the mean gap (the quadratic residues mod 11 forbid more of the small gaps). The curve 37a1, reported and not read, behaves the same (all pass; its control fails by 38 and 6). Out of sample in $[10^{12}, 10^{12} + 2\cdot10^8)$ (11a1 only; the first run of both curves hit its time limit): all six readings pass again ($z = -0.53, +0.98$; $\chi^2$ 168.8 on 165; $+0.98, +0.49, -1.41, +0.77$), the control fails by 79 and 36. Status: computed.

## Results

Code [r187.py](../r187.py) → [r187_1e9.json](../../../data/study/r187_1e9.json), [r187_1e12.json](../../../data/study/r187_1e12.json); check [r187_check.py](../r187_check.py). $N$ is the number of primes in the window; the binary readings use the primes with Kronecker symbol $+1$ (half of them).

| window | curve | even-$a_p$ density | P1 $z$ | P2 $z$ | P3 $\chi^2$/df (thinnings) | C1 gap after / before $z$ | C2 consecutive $z$ | C3 twins $z$ | control P1 / P2 $z$ |
|---|---|---|---|---|---|---|---|---|---|
| $10^9$ ($N$ = 4,814,936) | 11a1 | 0.33344 | $+0.07$ | $-0.41$ | 119.5 / 124 (85–138) | $-0.22$ / $-2.00$ | $+1.21$ | $+0.46$ | $-77.0$ / $+39.2$ |
| $10^9$ | 37a1 | 0.33319 | $+0.49$ | $+1.05$ | 123.8 / 124 (88–145) | $-0.95$ / $-0.79$ | $+1.50$ | $-0.34$ | $-37.5$ / $-5.7$ |
| $10^{12}$ ($N$ = 7,237,499; 11a1 only, the read curve) | 11a1 | 0.33375 | $-0.53$ | $+0.98$ | 168.8 / 165 (132–196) | $+0.98$ / $+0.49$ | $-1.41$ | $+0.77$ | $-79.4$ / $+36.0$ |

The Sato–Tate second moment $\langle c^2 \rangle$ is 0.2500 and 0.2501 (Sato–Tate: $1/4$), so the continuous label is the right one. The control's mean-gap reading fails by $+39$ because the gap $g$ after $p$ is forbidden when $p + g \equiv 0 \pmod{11}$, and the quadratic residues $\{1, 3, 4, 5, 9\}$ forbid four of the five gaps 2, 4, 6, 8, 10 ($g \equiv -p$: 10, 8, 7, 6, 2) against one for the non-residues, so the mean gap after a residue prime is 0.65 larger (21.09 against 20.45): a congruence effect the model predicts and the Frobenius label does not show.

## Round 188: the joint law, not only the mean

Registered ([round188.txt](../../../data/study/preregister/round188.txt)), 11a1 at $10^9$ ([r188.py](../r188.py) → [r188.json](../../../data/study/r188.json)): the $8 \times 8$ table of consecutive Sato–Tate values in equiprobable bins against the product of its margins, $\chi^2 = 36.1$ on 49 degrees of freedom (rule 78.7); the $8 \times 6$ table of (value, gap class $\{2, 4, 6, 8$–$12, 14$–$30, > 30\}$), $\chi^2 = 44.6$ on 35 (rule 60.1). Both pass: the Sato–Tate value of a prime is independent of its neighbours in law, not only in mean. The same tables with $p \bmod 11$ in place of the value: $\chi^2 = 179{,}542$ on 45 and $545{,}734$ on 81.

## What it says

With round 186: two non-abelian labels of a prime, the cube character of 10 and the mod-2 Frobenius of an elliptic curve, and one continuous label, the Sato–Tate value, are invisible to the prime's neighbours at the level of $10^{-3}$ in the pair probability and $10^{-3}$ in the correlation, while every congruence label is seen at tens of standard deviations in the same data. Statement (ours, computed): *the Hardy–Littlewood model's claim that all dependence between nearby primes runs through congruences holds for the Galois labels that are not congruences.* The joint Sato–Tate law of consecutive primes (C2) has no theorem behind it; here it is the product law to $z = +1.21$ and $-1.41$ on 4.8 and 7.2 million pairs.

## Validation

[r187_check.py](../r187_check.py) on the first $10^6$ numbers of the $10^9$ window: (1) $a_p = p + 1 - \#E(\mathbb{F}_p)$ by pari's point count for 2,000 primes; (2) the Kronecker label equals $p \bmod 11 \in \{1, 3, 4, 5, 9\}$ for every prime; (3) the even density and the P1 count recomputed in plain Python ($z = +0.97$ in the sub-window); (4) the Pearson correlation of $c(p)$ with the next gap recomputed ($z = -1.52$ in the sub-window).
