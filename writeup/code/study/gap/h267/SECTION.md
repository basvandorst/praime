## 311. Idea 44 (randomness inside, determinism outside): the rule is consistent and sharper than stated, but **every proved floor is indexed by $Y$ and charged per execution**, so randomness buys the median and never an exponent (h267; [`../gap/h267/NOTE.md`](../gap/h267/NOTE.md), `nd.py`, `nd2.py`, `nd3.py`, `piece.py`, `bal.py`, five json)

Idea 44 asks what randomness *inside* a Las Vegas procedure can buy, and offers its own modest
killer: "nothing here beats the deterministic wall by itself; it widens the design space". Both
halves are right; the second is now quantified, and the design space it names turns out to be
already in use in this repo.

**1. The rule, sharpened.** Section 184 records Li's $N^{9/28+o(1)}$ algorithm as Las Vegas in
expected time with "the randomization isolated to the factorization of $N^{9/28+o(1)}$
integers: if their divisor counts are supplied, the remaining computation is deterministic".
That isolation licenses a stronger rule than "Las Vegas is fine": **a random step is admissible
iff its output carries a certificate checkable inside the step's own budget** (a factorisation
is certified by multiplying back). Then the procedure is Las Vegas by construction rather than
by analysis, and the rule stays independent of the *candidate-testing* axis, on which section
184 rejects Li's method for a reason unrelated to randomness. *(Proposed for
`PLAN_GAP_25DEC.md` §0; that file is Bas's and was not edited.)*

**2. Proposition R, the quantifier lemma (proved).** Let $A$ be randomised and always correct.
If $L(Y)$ is a *per-execution charge* — for each $Y$ there are obligations $C(Y)$ with
$|C(Y)|\ge L(Y)$ and every correct execution discharges each at cost $\ge1$ — then
$\mathrm{cost}(A(Y,r))\ge L(Y)$ for every coin string $r$, hence $\mathbb E_r[\mathrm{cost}]\ge
L(Y)$. *Proof:* the charge is per execution and correctness is required of every $r$. $\square$
The lemma is trivial; the classification it forces is the content. **Randomness can average
over an obstruction indexed by a choice the algorithm makes; never over one indexed by the
input**, because $Y$ is quantified outside the coins — and 48 is a statement at every $Y$, 50 a
statement about cost at every $Y$.

| floor | kind of argument | binds Las Vegas | binds Monte Carlo | Yao needed |
|---|---|---|---|---|
| ND3 $2\sqrt2 Y^{1/4}$ (§293.4) | per-execution charge | **yes** | no | no |
| output size $\ge\ell^{1/2}$ (§286.4) | information / output size | **yes** | yes | no |
| near-divisor $\Theta(\sqrt\ell)$ (§288.3) | per-execution charge | **yes** | no | no |
| Theorem S (§302) | constraint on the *representation* | **yes**, per realisation | yes | no |
| §284 Proposition 1 | what a coefficient-blind *estimate* can prove | not a cost floor | — | — |
| Corollary G (§104) | **upper** bound, hull-walk cost law | not a lower bound | — | — |

Two corrections to the brief this fork was given: Proposition 1 is not a floor, and Corollary G
is an upper bound. **Yao's minimax is redundant, not inapplicable** — it is the tool for a floor
proved only in the worst case over inputs, and the project has none; each floor holds at every
$Y$, so the average under any distribution already equals the pointwise bound. The deeper
reason a distribution is awkward is section 307's: one integer input, no combinatorial
dimension. **Monte Carlo is where these floors stop** — ND3 and the near-divisor count charge
for *resolving* points, which a method allowed to be wrong may skip. So the floors are floors
because of the no-gambling rule: the third instance in three sections (305, 306, 311) of the
same finding, that the hardness is created by the rule and not by the problem.

**3. The three suggestions, priced.** *Random window weights* (idea 1, §247): the obstruction is
the admissible *length* ($\rho(H)=0.75,0.73,0.75$ at $0.35Y^{1/3}$, $0.10$–$0.13$ at
$2Y^{1/3}$), which no weight changes. *Random query point* (idea 12, §281): measured
counterproductive by $3.2$, and by pigeonhole, not luck — wheeling $Y\pm1$ forces $6\mid Y$;
§281's pincer binds every selection rule, random or not. *Random $a/q$* (idea 43, a sibling's
section): the exchange contracts iff $q<\sqrt N$, a property of the *forced* Farey denominator,
and randomising a quantity whose admissible range is forced cannot change the range.

**4. Where randomness does help, measured.** The one obstruction indexed by the algorithm's own
choice is the **cut point $x_0$**. (a) *The bad set is real, thin, and exact*: $P(x_0\mid Y) =
8.0\cdot10^{-4}$ in the top block at $10^8$, and at a divisor-aligned $x_0$ the harmonic route
fails for every $M$ with tail deficit **exactly $\tfrac12$ per integer point of $P$** —
$0.501, 0.491$ at one point; $0.990$ at two; $1.575, 1.503$ at three; $2.609, 2.419$ at five
(eight pieces, two scales, no counterexample), against $0.017$–$0.046$ at random $x_0$, which
have none. This confirms §286 item 3 and sharpens it to the exact multiple. (b) *The draw buys
the median, not the exponent*: $M_{\rm stable}$ has median $72$ and $328$ with maxima $552$ and
$4996$ at $10^8$ and $10^{10}$ — **tail factor $7.7$ then $15.2$**, reproducing §286's
$12.0, 17.7, 66.0$ in direction; median $M/\ell = 0.210, 0.234$ independently reproduces
§286's $0.208, 0.195, 0.194$. The balance is untouched: over random cut points at three scales
the fitted exponent of $\min_M[M+n_{\rm exc}(1/M)]$ is **$0.5068$** with $M^{*}=1.36\sqrt\ell$
and constant $2.613$, against §288's $0.5234$ (pooled $0.5121$), $1.29\sqrt\ell$, $2.51$ —
three independent agreements. And $\min_M[M+c/M]=2\sqrt c$ is invariant in form under replacing
a tail maximum by a median: the constant moves, the exponent cannot.

**5. A correction of record to ND3's constant (registered clause P2 failed).** On the
*realised* near-divisor count the per-$Y$ quantity $\min_M[M+|\mathrm{ND}(Y,M)|]$ sits **below**
$2\sqrt2\,Y^{1/4}$ at a large minority of random $Y$: min ratio $0.8090$ ($93$ of $200$ at
$10^8$), $0.8929$ ($58/100$ at $10^{10}$), $0.9511$ ($13/30$ at $10^{12}$), and held out at
$10^{13}$, $0.9574$ ($17/30$). The deficit shrinks like the relative fluctuation of a count of
size $Y^{1/4}$, i.e. $Y^{-1/8}$: $0.191\to0.107$ over two decades is a factor $0.560$ against
$100^{-1/8}=0.5623$. **Section 293 is not contradicted** — its $1.02$ is a mean over random $Y$
on a coarse log grid of $M$ (h250's `nd.py` read to check), mine a median on the full integer
grid, and a finer grid can only lower the value. The honest form is
$$\min_M\bigl[M+n_{\rm unres}(Y,M)\bigr] = 2\sqrt{2A}\,\bigl(1+O(Y^{-1/8})\bigr)\ \text{pointwise},
\qquad A=\lfloor\sqrt Y\rfloor,$$
exponent $1/4$ untouched. For *this* idea it strengthens the conclusion: the whole room a lucky
input could offer is a relative $Y^{-1/8}$, and the algorithm does not choose $Y$. Random-$Y$
control: $Y=10^k$ is divisor-rich and sits *above* the random-$Y$ median ($1.1597, 1.0599,
1.1137$ with $41, 61, 85$ divisors below $A$; $1.6716$ at $720720\cdot139$ with $240$), because
divisors lie in $\mathrm{ND}(Y,M)$ for every $M$ — a $10^k$-only measurement would have been an
artefact, which h250's random-$Y$ design already avoided.

**6. Derandomisation by conditional expectations is irrelevant, but the distinction stands.**
There is no product of independent coordinates to derandomise — one cut point per piece, one
$a/q$ per step. My registered inference that the Las Vegas/deterministic distinction therefore
collapses is **wrong**: the choice set has size $\asymp\ell$, not polylog, and testing one
offset costs the piece, so exhaustive derandomisation costs $\ell\sqrt\ell$ against the piece's
own $\sqrt\ell$ — a factor $\ell$.

**Registered clauses: 4 of 9 failed, three by my own hand.** P2 outright (item 5). P3(b) failed
as registered because the statistic I chose included $M=0$, where the deviation is $|\Psi|$
(two pieces scored $0.031, 0.066$); under the tail statistic it holds with minimum $0.448$ —
the same class of error h262 reported this afternoon. P3(c) failed: $13/40$ and $4/24$ outside
the registered band against a $10\,\%$ tolerance, because §286's tail is heavier than I allowed.
P5 falls with its premise, its conclusion surviving for an independent reason. P7, held out,
fails the registered band in P2's direction and **matches the corrected prediction hashed
before the run** (predicted minimum "about $0.97$", measured $0.9574$; predicted deficit below
$10^{12}$'s $0.049$, measured $0.043$). P1, P3(a), P4, P6 held; P8 half held. **A bug of mine,
caught mid-run:** the first `piece.py` built $N_t=Y(x_0^2-x_0t+t^2)$ in `int64`, which
overflows at $Y=10^{10}$, $x_0=10^5$ and reported $0$ integer points at divisor-aligned $x_0$ —
apparently refuting §286 item 3. Caught by arithmetic, not statistics: $x_0\mid Y$ forces
$N_0\equiv0\pmod{x_0^3}$, so an integer point exists by proof. Rebuilt in exact integers; the
first $10^{10}$ row is discarded. **Owed:** the $Y^{-1/8}$ law is fitted on one clean decade
pair, not proved; §286's $66.0$ at $10^{12}$ is not reproduced, only its direction. Score **47**.
