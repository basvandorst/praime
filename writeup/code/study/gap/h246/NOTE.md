# h246 — idea 21, the class-number face of the quadratic piece

Clock: started 11:53 UTC 27 Dec 2026; predictions registered 11:58 (sha256 in
`REGISTERED.sha256`); verdict fixed 12:40; held-out run after that.

## What idea 21 asks, and what was already there

Idea 21 says the face "should be stated as a theorem" and asks for the trade: pieces
$\asymp Y^{1/4}$ each costing $\ell^{1/5}$ (or $\ell^{1/4}$) against $Y^{1/3}$, with the
conditional barrier "under class-group hardness the generic degree-2 rung is infeasible".

Two things were already in the repo and I did not re-derive them:

* **Proposition 7** (`PAPER_BARRIER_27DEC.md`, section 265) already states the identity for
  every $a$ coprime to $p$, already calls it a barrier for point **50**, and already asserts
  in one line that it is **not** a barrier for point 49, "because no full period fits inside
  a ladder piece".
* **Section 285** (h242) proves the $a = 1$ case and verifies it on 154 + 517 primes.

So the theorem's *statement* was not the open part. The open part was that one line — and
idea 21 contradicts it, since the idea's barrier is aimed at the degree-2 **rung**, i.e. at
point 49. My job was to decide which is right, quantitatively. Section 265 is right.

## 1. P1 — the identity, re-verified independently

$h(-p) = \chi(a)\left[S(a,p) - \frac{a(p-1)(2p-1)}{6} + \frac{p-1}{2}\right]$, $p \equiv 3 \bmod 4$.

My own reduced-form count (`ident.py`), exact integers, $h$ from counting reduced binary
quadratic forms — no character sum, no floor sum: **0 failures in 56 $(p,a)$ pairs**,
32 near $10^3$ and 24 near $10^4$, with $a \in \{1,2,3,5\}$. Worked values
$S(1,1091) = 395687 \Rightarrow h(-1091) = 17$ and
$S(1,10091) = 33932709 \Rightarrow h(-10091) = 39$.

## 2. The theorem, with an honest hypothesis

**Theorem CN (class-number barrier).** Let $q \equiv 3 \pmod 4$ be prime and let
$\mathcal A$ be any algorithm computing $\sum_{t=0}^{q-1}\lfloor a t^2/q\rfloor$ exactly for
$\gcd(a,q) = 1$ in time $T(q)$. Then $h(-q)$ is computable in $T(q) + O(\log^{O(1)}q)$: by
Proposition 7 one floor sum and one Legendre symbol suffice. Consequently, if computing
$h(-q)$ for imaginary quadratic fields requires $q^{c-o(1)}$ classically, then
$T(q) \ge q^{c-o(1)}$.

*Hypothesis, stated and not hidden:* the input is a **full period** of a rational with
**prime** denominator $\equiv 3 \bmod 4$. What carries over to a general piece: nothing
beyond this, and that is the content of §3. Composite $q$ gives $H \ne h$ (section 285
measured this for all 345 composite $q \equiv 3\ (4)$ below 2000), and $q \equiv 1 \bmod 4$
degenerates to an elementary polynomial (section 285 item 6). So Theorem CN is a barrier for
the **full-period primitive**, which is point 50's object, and the hypothesis is a genuine
restriction rather than a formality.

**Direction of the reduction**, stated explicitly because the barrier is worthless if it is
stated backwards: the identity gives *floor sum $\Rightarrow$ class number*. Hardness of
class numbers therefore forbids a **fast full-period floor sum**. It does **not** forbid a
fast partial sum, and it does **not** forbid a fast vertex count that never forms an exact
piece sum. The converse direction (class number $\Rightarrow$ floor sum) is also true by the
same identity, but it is the forward direction that carries the barrier.

## 3. Reason 1: the hypothesis is unsatisfiable inside a ladder piece

On a degree-2 piece at $x_0$ the quadratic Taylor coefficient of $Y/(x_0+t)$ is
$\alpha = Y/x_0^3$, and the piece length is $\ell = (x_0^4/Y)^{1/3}$. Theorem CN needs a
rational $a/q$ with (i) a full period inside the piece, so $q \le \ell$, and (ii) the same
floors as $\alpha$ on the piece, since otherwise it is a different sum.

My registered derivation D1 priced (ii) by equidistribution — a perturbation
$\varepsilon = |\alpha - a/q|$ moves $\asymp \varepsilon\ell^3$ of the $\ell$ fractional
parts across integers, so faithfulness needs $\varepsilon \lesssim \ell^{-3}$ and hence
$q \gtrsim \ell^{3/2}$. **That model was refuted by its own clause (P3)**: the measured
mismatch count is a factor 31, 66, 132 *smaller* than $\varepsilon\ell^3$ at
$Y = 10^8, 10^{10}, 10^{12}$, decaying like $\ell^{-1/2}$ (fitted $-0.506$). The reason is
that the approximant's fractional parts $\{at^2/q\}$ live on a lattice of spacing $1/q$, so
no mismatch is possible at all until $\varepsilon t^2 \gtrsim 1/q$. Faithfulness is *easier*
than I assumed, which cuts against my own dichotomy, so I re-tested it with no model at all.

**Model-free measurement** (`zero.py`): let $q_{\rm zero}$ be the smallest convergent
denominator of $\alpha$ with $\lfloor (a/q)t^2\rfloor = \lfloor\alpha t^2\rfloor$ at
*every* $t \le \ell$ — exact integer arithmetic, no heuristic.

| $Y$ | pieces | $q_{\rm zero} > \ell$ | min ratio | median ratio | median $\log q_{\rm zero}/\log\ell$ | median $\ell$ |
|---|---|---|---|---|---|---|
| $10^8$ | 50 | **100 %** | 2.52 | 8.79 | 1.414 | 219 |
| $10^{10}$ | 50 | **100 %** | 2.60 | 19.51 | 1.450 | 882 |
| $10^{12}$ | 50 | **100 %** | 7.96 | 47.43 | 1.449 | 4465 |
| $10^{14}$ (held out) | 40 | **100 %** | 4.92 | 102.25 | 1.462 | 18002 |

So $q_{\rm zero} \asymp \ell^{1.45}$ and the median period is 8.8 to 102 times the piece that
would have to contain it, **widening like $\ell^{1/2}$** (ratios $8.8, 19.5, 47.4, 102.3$
against $\sqrt\ell = 14.8, 29.7, 66.8, 134.2$, i.e. $0.59$–$0.76\sqrt\ell$). The minimum over
190 pieces is 2.52: never once close to 1. Conditions (i) and (ii) are incompatible, and the
smallest-faithful-denominator measurement needs no model to say so.

The earlier P2 run (`dicho.py`), using the refuted $\ell^{-3}$ tolerance, agrees:
$q_f > \ell$ for 100 % of 300 pieces, median $\log q_f/\log\ell = 1.470, 1.477, 1.471$.

## 4. Reason 2: even granting the hypothesis, the cost is absorbed

Priced in idea 21's own accounting (`trade.py`): pieces cut at Taylor error 1,
$\ell(x) = (x^4/Y)^{1/3}$, bottom $z = Y^{1/4}$, per-piece cost $\ell^\kappa$. Per dyadic
block the contribution is $x\,\ell^{\kappa-1} = x^{(4\kappa-1)/3}Y^{(1-\kappa)/3}$, which is
bottom-dominated for $\kappa < 1/4$ and top-dominated above, giving

$$T(\kappa) \;=\; Y^{\max\left(\frac14,\ \frac{2\kappa+1}{6}\right)} .$$

| $\kappa$ | 0 | 1/5 | 1/4 | 1/3 | 1/2 | 3/5 |
|---|---|---|---|---|---|---|
| fitted exponent, $Y = 10^8 \dots 10^{14}$ | 0.2582 | 0.2763 | 0.2837 | 0.2991 | 0.3398 | 0.3689 |
| closed form | 1/4 | 1/4 | 1/4 | 5/18 | 1/3 | 11/30 |

Beating $Y^{1/3}$ needs only $\kappa < 1/2$; measured threshold $\kappa^{\ast} = 0.476$
against the asymptote $1/2$. Both candidate class-number exponents are far below it. Even
charging the **true** discriminant size $q \asymp \ell^{1.45}$ from §3, the per-piece
exponent is $\kappa_{\rm eff} = 1.45/4 = 0.3625$ unconditionally and $1.45/5 = 0.29$ under
ERH, with totals $Y^{0.288}$ and $Y^{0.263}$ — still under $Y^{1/3}$.

**Idea 21's expectation is therefore refuted**: the ladder's $Y^{1/4}$ *is* free of the
class-number cost, to within a log. The pieces where a class-number computation would be
charged are the short ones at the bottom, and short pieces are cheap; the cost is absorbed
by the same balance that produced $Y^{1/4}$ in the first place.

This does not rescue the ladder. Degree 2 remains impossible for the reasons already proved
(Propositions 2–4): the $\Theta(\ell)$ floor mismatches of the error-$1$ piece, the output
floor $C = \max(1/2, c_L)$, and the domain pinning $x A_2^{1/3} = Y^{1/3}$. The finding here
is narrower and is about *attribution*: class numbers are not what kills the rung.

## 5. The Shanks discrepancy, resolved and then made irrelevant

*Recall only; `references/` holds just Bourgain–Watt and Li–Yang.* I believe the apparent
conflict dissolves because **both** figures are Shanks': baby-step giant-step on the class
group gives $O(D^{1/4+\varepsilon})$ unconditionally, and under ERH, with the analytic class
number formula evaluated to higher precision, $O(D^{1/5+\varepsilon})$. Idea 21 quoted the
conditional exponent and section 285 the unconditional one; neither is wrong.

More useful than resolving it: **it does not matter**. Both $1/4$ and $1/5$ sit below every
threshold computed in §4, and both are powers rather than polylog, so

* for point **50**: the barrier holds either way (a power, not polylog);
* for point **49**: the barrier fails either way (absorbed, and the hypothesis unsatisfiable).

A verdict that is identical under both readings does not depend on the recalled exponent.

## 6. What the barrier does not cover

(i) Partial sums over a piece — the ladder's actual primitive, for which no identity is
known. (ii) Any method computing $V(Y)$ without ever forming an exact piece sum. (iii)
Composite $q$ and $q \equiv 1 \bmod 4$, where the identity degenerates. (iv) Quantum
algorithms (Hallgren, *recall*), where class numbers are polynomial and the barrier is void.

## Registered clauses: what failed

* **P3 refuted.** The $\varepsilon\ell^3$ mismatch law is wrong by factors 31–132, decaying
  like $\ell^{-1/2}$. It failed **against my own dichotomy**, which it was registered to
  support — the correct mechanism (lattice spacing $1/q$ of the approximant's own fractional
  parts) makes faithfulness easier than D1 assumed. Repaired by the model-free $q_{\rm zero}$
  measurement, which is the stronger statement anyway.
* **P4 failed in three of four clauses**, all marginally and all in the same direction:
  measured 0.2763 at $\kappa = 1/5$ (registered $0.250 \pm 0.020$), 0.2837 at $\kappa = 1/4$
  ($0.250 \pm 0.025$), and $\kappa^{\ast} = 0.476$ ($0.500 \pm 0.020$); only $\kappa = 1/2$
  held (0.3398 vs $0.333 \pm 0.020$). The asymptotic closed form is confirmed in shape but my
  bars were too tight for $Y \le 10^{14}$: pure finite-size drift is already $+0.008$ at
  $\kappa = 0$, where the answer is exactly $1/4$ by construction, and the drift grows with
  $\kappa$ and is worst in the crossover $1/4 < \kappa < 0.4$. The conclusions use only the
  ordering $\kappa < \kappa^{\ast}$, which is unaffected.
* **P6 failed, marginally**: median $h(-q_f) = 88$ at $Y = 10^{10}$ against a registered
  $> 100$. The class numbers arising are genuine but somewhat smaller than I guessed.
* **P1, P2, P5 held** at every scale, P5 held out after the verdict was fixed.

## Owed

The exponent 1.45 in $q_{\rm zero} \asymp \ell^{1.45}$ is measured at four scales, not
derived; the refuted P3 shows my first attempt at deriving it was wrong, and I do not have a
replacement. Nothing in the verdict depends on its value, only on $q_{\rm zero} > \ell$,
which is measured directly at 190 pieces with minimum ratio 2.52.
