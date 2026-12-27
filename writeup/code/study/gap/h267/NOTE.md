# h267 — idea 44: randomness inside, determinism outside

Registered 16:03 UTC 27 Dec 2026 (`PREDICTION.txt`, sha256 in `REGISTERED.sha256`);
`VERDICT_BEFORE_HELDOUT.txt` hashed before the held-out $10^{13}$ run.

Clause tested, verbatim from `notes/IDEAS_50_26DEC.md`:

> **44. Randomness inside, determinism outside.** The rule forbids gambling on the output, not
> inside the computation. A Las Vegas procedure that always outputs the exact gap, with polylog
> expected cost, would count. Where could randomness help? Random smooth weights for idea 1's
> window average (a random window of length $H$ is typical), random choice of the query point in
> idea 12, random $a/q$ in idea 43. Derandomise afterwards by conditional expectations if the
> analysis permits. Kills it: nothing here beats the deterministic wall by itself; it widens the
> design space.

## Verdict

The idea's own killer is right. Its "widens the design space" is also right, but the design
space it widens is already in use in this repo and its size is now measured: randomness inside
buys **the median instead of the tail maximum** at the architecture's choice points — a factor
$7.7$ at $Y=10^8$ and $15.2$ at $10^{10}$ — and **provably nothing in any exponent**, because
every floor the project has proved is indexed by the input $Y$ and charged per execution, so it
binds each coin string of a Las Vegas algorithm separately. Score **47**, unmoved.

## 1. The rule, and why it is consistent

Las Vegas (always correct, random cost) is admissible; Monte Carlo (sometimes wrong) is
gambling on the output and is not. Section 184 records that Li's $N^{9/28+o(1)}$ algorithm for
$D(N)$ is itself Las Vegas in expected time, with — in the paper's own words quoted there —
"the randomization is isolated to the factorization of $N^{9/28+o(1)}$ integers: if their
divisor counts are supplied, the remaining computation is deterministic".

That isolation is the point, and it licenses a sharper rule than "Las Vegas is fine":

> **A random step is admissible iff its output carries a certificate checkable inside the
> step's own budget.**

A factorisation is certified by multiplying back. Under this rule the whole procedure is Las
Vegas by construction rather than by analysis, and the rule stays independent of the *other*
axis that section 184 identified — candidate testing — on which Li's method fails for a
separate reason that has nothing to do with randomness.

## 2. The quantifier lemma (proved)

**Proposition R.** Let $A$ be a randomised algorithm which, on input $Y$ and coin string $r$,
halts with the exact answer. Suppose $L(Y)$ is a *per-execution charge*: for each $Y$ there are
obligations $C(Y)$ with $|C(Y)| \ge L(Y)$, and every correct execution on $Y$ discharges each
obligation at cost $\ge 1$. Then $\mathrm{cost}(A(Y,r)) \ge L(Y)$ for **every** $r$, hence
$\mathbb E_r[\mathrm{cost}] \ge L(Y)$.

*Proof.* The charge is levied per execution, and correctness is required of every $r$. $\square$

The proposition is trivial; the content is the classification it forces. Randomness can average
over an obstruction indexed by a choice the **algorithm** makes; it can never average over one
indexed by the **input**, because the input is quantified outside the coins. Point 48 is a
statement at every $Y$ and point 50 a statement about cost at every $Y$: in both the quantifier
order is fixed before any coin is flipped.

## 3. Which floors survive randomisation, and by what argument

| floor | what it charges | kind of argument | binds Las Vegas? | binds Monte Carlo? | Yao needed? |
|---|---|---|---|---|---|
| ND3, $2\sqrt2\,Y^{1/4}$ (§293.4) | $\ge 1$ per harmonic, $\ge 1$ per unresolved point | per-execution charge | **yes**, every $r$ | no — an MC method may leave points unresolved | no: pointwise in $Y$ |
| output size $\ge \ell^{1/2}$ (§286.4) | the $\ell/M$ corrections must be emitted | information / output size | **yes** | yes | no |
| near-divisor count $\Theta(\sqrt\ell)$ (§288.3) | each of $n_{\rm exc}$ points must be decided | per-execution charge | **yes** | no | no |
| Theorem S, $T \ge \frac{\pi}{\ln2}(2N^{*}-1-D)$ (§302) | height against jump count | constraint on the *representation* | **yes**, per realisation | yes | no |
| §284 Proposition 1 | — | classifies what a coefficient-blind *estimate* can prove | not a cost floor | not a cost floor | n/a |
| Corollary G (§104) | — | **upper** bound: cost law for the hull walk at almost every prime | not a lower bound | n/a | n/a |

Two entries of the brief I was given are corrected here: Proposition 1 is not a floor, and
Corollary G is an upper bound, not a floor. Randomisation is simply orthogonal to both.

**Yao's minimax principle is redundant, not inapplicable.** It is the tool for a floor proved
only in the worst case over inputs; the project has none. Each floor above holds at every $Y$
(ND3 up to the fluctuation of item 4), so the average under any distribution on $Y$ in a dyadic
range already equals the pointwise bound, and no hard distribution needs exhibiting. The deeper
reason a distribution would be awkward is the same one section 307 found from the reduction
side: the input is a single integer with no combinatorial dimension to spread a distribution
along. Two different frames, one diagnosis.

**Monte Carlo is where the floors stop.** ND3 and the near-divisor count charge for *resolving*
points, and a method allowed to be wrong may skip them. So the project's own floors are floors
precisely because of the no-gambling rule — the third instance in three sections (305, 306,
311) of the same finding: the hardness is created by the rule, not the problem.

## 4. The three concrete suggestions, priced

**Random smooth weights for the window average (idea 1, §247).** What randomness would buy is a
*typical* window instead of a worst one. Already settled against: §247 measures
$\rho(H) = 0.75, 0.73, 0.75$ at the admissible length $0.35Y^{1/3}$ and $0.10$–$0.13$ at
$2Y^{1/3}$, and a window long enough to truncate below $K_0$ is not admissible at all. The
obstruction is the admissible *length*, which no choice of weight changes.

**Random query point (idea 12, §281).** Measured counterproductive by a factor $3.2$ — and not
by bad luck but by pigeonhole: wheeling $Y\pm1$ forces $6 \mid Y$. §281's pincer applies to any
selection rule, random or not: either the divisor effect is negligible, so no selection is
needed, or it is not, and no affordable selection certifies its absence.

**Random $a/q$ (idea 43).** A sibling fork is working idea 43 itself; only the randomisation
aspect is priced here. The exchange $N \mapsto q^2/N$ contracts iff $q < \sqrt N$, which is a
property of the *forced* Farey denominator at that step, not of how $a/q$ is drawn. Randomising
a quantity whose admissible range is forced cannot change the range.

## 5. Where randomness does help, measured

The one place the obstruction is indexed by the algorithm's own choice is the **cut point $x_0$**
of a degree-2 piece. Both halves of the answer are measured (`piece.py`, `piece.json`,
`bal.py`, `bal.json`; $\Psi$ exact via $P(t)=N_t/D$, $N_t = Y(x_0^2-x_0t+t^2)$, $D = x_0^3$,
residues built in Python integers and phases advanced by addition only).

**(a) There is a bad set, it is thin, and it is exactly characterised.** $P(x_0\mid Y) = 8.0
\cdot 10^{-4}$ in the top block at $10^8$ ($4$ divisors) and $1.0\cdot10^{-4}$ at $10^{10}$
($5$). At a divisor-aligned $x_0$ the harmonic route fails for **every** $M$, with tail deficit
exactly $\tfrac12$ per integer point of $P$:

| $Y$ | $x_0$ | $\ell$ | integer points | tail deficit |
|---|---|---|---|---|
| $10^{8}$ | $6250$ | $248$ | $1$ | $0.501$ |
| $10^{8}$ | $6400$ | $256$ | $1$ | $0.491$ |
| $10^{8}$ | $8000$ | $345$ | $3$ | $1.575$ |
| $10^{8}$ | $10000$ | $464$ | $5$ | $2.609$ |
| $10^{10}$ | $62500$ | $1151$ | $2$ | $0.990$ |
| $10^{10}$ | $64000$ | $1188$ | $3$ | $1.503$ |
| $10^{10}$ | $78125$ | $1550$ | $1$ | $0.514$ |
| $10^{10}$ | $80000$ | $1600$ | $5$ | $2.419$ |

Eight pieces, two scales, no counterexample: the deficit is $\tfrac12\cdot(\text{integer
points})$ to within the ordinary truncation error. Random $x_0$ give $0$ integer points and
tail $0.017$–$0.046$. This confirms §286 item 3 and sharpens it to the exact multiple.

**(b) What the random draw buys is the median, not the exponent.** Over random $x_0$,
$M_{\rm stable}$ has median $72$ ($10^8$) and $328$ ($10^{10}$) with maxima $552$ and $4996$:
**tail factor $7.7$ then $15.2$**, growing with scale, reproducing §286's $12.0, 17.7, 66.0$ in
direction. Median $M/\ell = 0.210, 0.234$ independently reproduces §286's $0.208, 0.195,
0.194$. But the balance is untouched: over random cut points at three scales the fitted
exponent of $\min_M[M + n_{\rm exc}(1/M)]$ against $\ell$ is **$0.5068$**, with
$M^{*} = 1.36\sqrt\ell$ and constant $2.613$ — against §288's $0.5234$ (pooled $0.5121$),
$1.29\sqrt\ell$, $2.51$. Three independent agreements, and $\min_M[M + c/M] = 2\sqrt c$ is
invariant in form under replacing a tail-maximum $c$ by a median $c$: the constant moves, the
exponent cannot.

## 6. A correction of record to ND3's constant (P2 failed)

On the **realised** near-divisor count the per-$Y$ quantity $\min_M[M+|\mathrm{ND}(Y,M)|]$ sits
*below* $2\sqrt2\,Y^{1/4}$ at a large minority of random $Y$ (`nd.py`, `nd_main.json`):

| $Y$ near | $n$ | min ratio | median | max | below $1.00$ |
|---|---|---|---|---|---|
| $10^{8}$ | $200$ | $0.8090$ | $1.0082$ | $1.2625$ | $93$ |
| $10^{10}$ | $100$ | $0.8929$ | $0.9897$ | $1.1487$ | $58$ |
| $10^{12}$ | $30$ | $0.9511$ | $1.0104$ | $1.0684$ | $13$ |
| $10^{13}$ (held out) | $30$ | $0.9574$ | $0.9940$ | $1.0564$ | $17$ |

The deficit shrinks like the relative fluctuation of a count of size $Y^{1/4}$, i.e. $Y^{-1/8}$:
$0.191 \to 0.107$ over two decades is a factor $0.560$ against $100^{-1/8} = 0.5623$ (the later
steps have smaller samples, which biases a minimum, so only the first step is a clean test).
**Section 293 is not contradicted**: its $1.0238/1.0231/1.0239$ is a mean over random $Y$ on a
coarse log grid of $M$ (I read `gap/h250/nd.py` to check), mine a median on the full integer
grid, and a finer grid can only lower the value. The honest statement is
$$\min_M\bigl[M + n_{\rm unres}(Y,M)\bigr] \;=\; 2\sqrt{2A}\,\bigl(1 + O(Y^{-1/8})\bigr)
\quad\text{pointwise},\qquad A = \lfloor\sqrt Y\rfloor,$$
with the exponent $1/4$ untouched. For the randomisation question this *strengthens* the
conclusion: the entire room a lucky input could offer is a relative $Y^{-1/8}$, and the
algorithm does not get to choose $Y$ anyway.

**Random-$Y$ control, and why it matters here** (`nd3.py`, `nd_control.json`): $Y = 10^k$ is
divisor-rich and sits *above* the random-$Y$ median — ratio $1.1597, 1.0599, 1.1137$ with $41,
61, 85$ divisors below $A$, and $1.6716$ at $Y = 720720\cdot139$ with $240$ — because divisors
lie in $\mathrm{ND}(Y,M)$ for every $M$. A $10^k$-only measurement of this quantity would have
been an artefact; h250's random-$Y$ design already avoided it.

## 7. Derandomisation by conditional expectations (P8, half wrong as registered)

Conditional expectations derandomises a cost or error that is an expectation over a product of
independent coordinates. The architecture's choices are single draws — one cut point per piece,
one $a/q$ per step — so there is no product space and the method does not apply. But my
registered second half, that the Las Vegas/deterministic distinction therefore collapses, is
**wrong**: the cut-point choice set has size $\asymp\ell$, not polylog, and testing one offset
costs the piece itself, so exhaustive derandomisation costs $\ell\cdot\sqrt\ell$ against the
piece's own $\sqrt\ell$ budget — a factor $\ell$. The distinction stands; it just buys a
constant.

## Clauses: 4 of 9 failed, three of them my own fault

- **P1** holds (proof, item 2). **P4** holds ($7.7 \ge 5$; $15.2 > 7.7$). **P6** holds
  ($0.5068 \in [0.47,0.53]$). **P3(a)** holds ($8.0\cdot10^{-4} \le 10^{-3}$).
- **P2 FAILED** outright — item 6. The registered claim that ND3 is pointwise from below on the
  realised count is false; the exponent survives, the constant does not.
- **P3(b) failed as registered**: I registered "min over $M \le 4\ell$ of $|\Psi_M-\Psi|$", a
  statistic that includes $M=0$, where the partial sum is $0$ and the deviation is $|\Psi|$ —
  so two divisor-aligned pieces scored $0.031$ and $0.066$ and the clause failed. Under the
  correct statistic (the tail deviation) it holds with minimum $0.448$. Same class of mistake
  as h262 reported this afternoon: a statistic that does not measure what the clause means.
- **P3(c) FAILED**: $13/40$ at $10^8$ and $4/24$ at $10^{10}$ fall outside the registered band
  $M_{\rm stable}/\ell \in [0.05,0.60]$, against a registered tolerance of $10\,\%$. The median
  is right and the spread is far wider than I allowed — which is §286's heavy tail, i.e. the
  finding of item 5(b) seen from the other end.
- **P5** fails with its premise P2, though its conclusion (Yao redundant) survives for the
  independent reason that the floors hold at every $Y$ up to the stated fluctuation.
- **P7 (held out)** fails the registered band $[1.00,1.10]$ in the direction P2 failed, and
  matches the corrected prediction written into `VERDICT_BEFORE_HELDOUT.txt` before the run:
  predicted minimum "about $0.97$", measured $0.9574$; predicted deficit smaller than at
  $10^{12}$, and $0.043 < 0.049$.
- **P8**: first half holds, second half wrong as registered (item 7).

## A bug of my own, caught mid-run

The first version of `piece.py` built $N_t = Y(x_0^2-x_0t+t^2)$ in an `int64` array; at
$Y = 10^{10}$, $x_0 = 10^5$ that reaches $10^{20}$ and silently overflows, which reported
$0$ integer points at every divisor-aligned $x_0$ and a tail deficit of $0.000$ — i.e. it
appeared to *refute* §286 item 3. The giveaway was arithmetic, not statistical: $x_0 \mid Y$
forces $N_0 = Yx_0^2 \equiv 0 \pmod{x_0^3}$, so at least one integer point exists by proof, and
a measurement saying otherwise had to be wrong. Fixed by building the residues with Python
integers and advancing the phase by addition only (both exact); the $10^{10}$ row of the first
run is discarded and the rerun is what is reported above.

## Owed

- The $Y^{-1/8}$ fluctuation law of item 6 is fitted on one clean decade pair and matches its
  derivation; it is not proved here.
- Item 5(b)'s tail factor is measured at two scales with $40$ and $24$ pieces; §286's $66.0$ at
  $10^{12}$ is not reproduced here, only its direction.
- The rule statement of item 1 is a proposal for `PLAN_GAP_25DEC.md` §0 and is Bas's to adopt;
  this fork did not edit that file.
