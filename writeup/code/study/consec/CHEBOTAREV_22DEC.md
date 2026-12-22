# Round 186: a non-abelian label of a prime does not know where the prime stands

**In short.** A different angle on the prime distribution: every correlation between nearby primes that the Hardy–Littlewood model allows runs through congruences. A label of a prime that is not a congruence is its splitting in a non-abelian extension. Taken here: for $p \equiv 1 \pmod 3$, $\chi(p) = 1$ if 10 is a cube modulo $p$ (Euler's criterion $10^{(p-1)/3} \equiv 1$), the splitting of $p$ in $\mathbb{Q}(\zeta_3, 10^{1/3})$ with group $S_3$; Chebotarev gives density $1/3$ and no residue class of $p$ determines $\chi$. Prediction stated before the count ([round186.txt](../../../data/study/preregister/round186.txt)): $\chi$ is independent of the prime's position among the primes. Three registered readings, in $[10^9, 1.1\cdot10^9)$ and out of sample in $[10^{12}, 10^{12} + 5\cdot10^8)$: (P1) consecutive primes both $\equiv 1 \pmod 3$ carry the label together exactly as often as independence says ($z = +0.10$ and $-0.53$ on 1.1 and 4.2 million pairs); (P2) the mean gap after a labelled prime equals that after an unlabelled one ($z = +1.43$, $+2.18$); (P3) the gap law of the labelled set is that of a Bernoulli($1/3$) thinning of the primes $\equiv 1 \pmod 3$ ($\chi^2$ 122.6 on 123 and 133.7 on 164, inside the range of 20 thinnings). The positive control, the quadratic label "10 is a square mod $p$", which is the congruence $p \bmod 40$, fails P1 by $28$ and $57$ standard deviations and P3 by factors of $10^3$ (the Lemke Oliver–Soundararajan effect), so the test sees a congruence label at once. The same for the cube character of 2 (all pass; P2 $z = -0.55$, $-2.56$). Status: computed. New to this archive: a search for a consecutive-prime bias in non-abelian Chebotarev classes found none in print.

## Why this is a different question

Rounds 56–185 ask how the positions of the primes depend on each other; the answer is always the singular series, a product over primes $p$ of local factors, that is, of residue-class information. Here the question is turned around: take the finest arithmetic information about a single prime that is *not* residue-class information, and ask whether the positions know it. In the Hardy–Littlewood model they cannot: the model has no term that is not a congruence. In the Chebotarev density theorem for the compositum of $\mathbb{Q}(\zeta_3, 10^{1/3})$ with any cyclotomic field the Galois group is a direct product (the cubic field is linearly disjoint from every abelian field), so the single-prime label is independent of every residue class; what the model does not say is whether the *pair* (label of $p$, position of $p$ relative to the next prime) is independent. The readings test that at the level of $10^{-3}$ in the pair probability. The quadratic control shows what a congruence label does under the same readings. (Checked on the $10^9$ window: the density of $\chi$ is $0.333 \pm 0.001$ in every class of $p$ modulo 4, 5, 7, 8, 9 and 40, as linear disjointness requires.)

## Results

Code [r186.py](../r186.py) → [r186_1e9.json](../../../data/study/r186_1e9.json), [r186_1e12.json](../../../data/study/r186_1e12.json); check [r186_check.py](../r186_check.py).

| window | label | density | P1 $z$ (pairs) | P2 mean gap after 1 / after 0, $z$ | P3 $\chi^2$ / df (20 thinnings: range) | verdict |
|---|---|---|---|---|---|---|
| $10^9$ | 10 cube | 0.33294 | $+0.10$ (1,077,506) | 21.193 / 21.157, $+1.43$ | 122.6 / 123 (90–129) | all pass |
| $10^9$ | 2 cube | 0.33331 | $+1.89$ | 21.160 / 21.174, $-0.55$ | 133.7 / 123 (97–148) | all pass |
| $10^9$ | 10 square (control) | 0.50015 | $-27.78$ (4,814,935) | 20.779 / 20.758, $+1.30$ | 124,737 / 71 (47–86) | P1, P3 fail as predicted |
| $10^{12}$ | 10 cube | 0.33321 | $-0.53$ (4,150,015) | 28.037 / 27.999, $+2.18$ | 133.7 / 164 (126–185) | all pass |
| $10^{12}$ | 2 cube | 0.33312 | $-0.05$ | 27.982 / 28.026, $-2.56$ | 180.7 / 164 (136–192) | all pass |
| $10^{12}$ | 10 square (control) | 0.49991 | $-56.73$ (18,097,324) | 27.616 / 27.641, $-2.17$ | 518,510 / 107 (65–115) | P1, P3 fail as predicted |

Remarks. P2 for the cube of 10 has the same sign at both scales ($+1.43$, $+2.18$; about $2.6\sigma$ combined), the cube of 2 the opposite sign; nothing is read into it, and a third window would be the registered next step if anyone wants to. The control's P1 is the diagonal deficit of Lemke Oliver–Soundararajan for the classes mod 40 that make 10 a square; its P2 passes, because the mean gap after a prime does not depend on its class mod 40 at this precision while the *joint* class of consecutive primes does.

## Relation to the loops of rounds 176–185

A residue class is a loop with a cadence of its own (round 177: a 30-periodic law, champions 30 and 60), because the congruence enters the singular series. The set $A$ of this round is a loop of density $1/3$ inside the class $1 \bmod 3$ that is *not* a residue class, and it has no cadence of its own beyond the thinning (P3): its gap law is the class's gap law thinned at random. So, within the precision of today's data, the loops of the primes with their own rhythm are exactly the congruence loops.

## What it says

To the precision of these counts, a prime's splitting in an $S_3$ extension is invisible to its neighbours, and its neighbours are invisible to it, while a quadratic label is seen at 57 standard deviations in the same data. This is the behaviour the Hardy–Littlewood model has no choice but to predict, and it is the first time this archive tests the model on a label it cannot express. Statement (ours, computed): *non-abelian Chebotarev labels of consecutive primes are independent of each other and of the gap between them; abelian labels are not.* A proof would need the pair-level analogue of Chebotarev for linearly disjoint extensions with the positional condition, which is as open as the twin-prime conjecture.

## Validation

[r186_check.py](../r186_check.py): on the first $2\cdot10^6$ of each window with `sympy.primerange` and plain `pow`: (1) the density of the label (0.3352 and 0.3367 on 48,328 and 36,221 primes $\equiv 1 \pmod 3$); (3) P1 recounted ($z = -0.37$, $-0.27$ in the sub-windows); (4) the quadratic label equals the congruence $p \bmod 40 \in \{1, 3, 9, 13, 27, 31, 37, 39\}$ for every prime of the sub-window.
