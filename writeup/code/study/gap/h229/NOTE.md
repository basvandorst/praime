# h229. Point 49: the arithmetic of the square condition in the regime $N \ll q$

Registered 23:33:32 UTC 26 Dec 2026 ([`PREDICTION.txt`](PREDICTION.txt), [`REGISTERED.sha256`](REGISTERED.sha256))
before any run. Directive: the one object section 270 leaves untried — attacks (a) Fermat/Lehman
enumeration, (b) class-group arithmetic, (c) a sieve over the progression with the modulus factored —
on "find $s$ in a short progression with $s^2 \bmod 4Aq$ in a short interval".

Scripts: [`exponents.py`](exponents.py), [`regime.py`](regime.py), [`gaps.py`](gaps.py),
[`nondegen.py`](nondegen.py), [`neardiv.py`](neardiv.py), [`floordiff.py`](floordiff.py),
[`reprice.py`](reprice.py); json beside each.

## 0. Summary

1. **The required exponent is not the one the brief carried.** Beating $Y^{1/3}$ needs
   $c < c^{\ast}(d) = (2d-1)/(3d) = 2/3 - 1/(3d)$, and the architecture's own floor is $c \ge 1/2$.
   Since $c^{\ast}(2) = 1/2$ **exactly**, $d = 2$ cannot beat $Y^{1/3}$ *even with free location* —
   section 270's "break-even" has a reason, and it is the output size.
2. **Attack (a) is complete and never sublinear.** Implemented exactly: $0$ misses and $0$ false
   positives against integer brute force at all six scales, at cost $U = \ell\,Y/x_0^2 \ge \ell$.
3. **Attacks (b) and (c) are excluded at their premises**, each for a stated structural reason.
4. **The mechanism (P7): the three-distance theorem has no degree-2 analogue.** Same modulus, same
   piece: the linear Taylor part has **3** distinct gaps, the quadratic has **$N$** of them
   ($0.989$–$0.998$ of $N$, growth slope $0.9998$). That is why $d=1$ location is polylog by Euclid
   and $d=2$ location has no known sublinear method — the sharpest form of 49's barrier.
5. **Out of directive scope, and it re-prices the whole ladder:** a piece whose length is set by
   Taylor error $< 1$ — the definition used in sections 261/266/268/270 — has
   $\lfloor P(t)\rfloor \ne \lfloor Y/(x_0+t)\rfloor$ on a **constant fraction $1/(d+2)$** of the
   piece (derived; measured $0.247$–$0.249$ at $d=2$ against $1/4$, $0.195$–$0.197$ at $d=3$ against
   $1/5$). Forcing error $< 1/M$ instead moves the break-even degree from $2$ to $3$.

## 1. The regime, and the exponent a locator must hit (P1, holds exactly)

A degree-$d$ Taylor piece of $Y/x$ at integer $x_0$: $Y/(x_0+t) = \sum_j (-1)^j Y x_0^{-(j+1)} t^j$,
so for $d = 2$, $P(t) = (At^2+Bt+C)/q$ with
$$A = Y,\quad B = -Yx_0,\quad C = Yx_0^2,\quad q = x_0^3,$$
and $\ell_d = (x_0^{d+2}/Y)^{1/(d+1)}$ (the length at which the first omitted term reaches $1$:
$Y\ell^3/x_0^4 = 1$ for $d=2$). Tolerance $1/M$ with $M = \lfloor\sqrt\ell\rfloor$; the near-integer
points are $t$ with $(At^2+Bt+C) \bmod q$ within $q/M$ of $0$.

With a per-piece cost $\ell^c$ the band total is top-dominated at $Y^{(1+cd)/(2(d+1))}$
(section 268's correction). Solving $(1+cd)/(2(d+1)) = 1/3$ gives, symbolically
([`exponents.py`](exponents.py), [`exponents.json`](exponents.json)):

$$c^{\ast}(d) \;=\; \frac{2d-1}{3d} \;=\; \frac23 - \frac{1}{3d}, \qquad c^{\ast} \to \tfrac23 .$$

| $d$ | $c^{\ast}(d)$ | total at $c=1/2$ | beats $Y^{1/3}$ | slack over the floor $1/2$ |
|---|---|---|---|---|
| 1 | $1/3 = 0.3333$ | $3/8 = 0.3750$ | no | $-0.1667$ |
| **2** | $\mathbf{1/2 = 0.5000}$ | $\mathbf{1/3 = 0.3333}$ | **no** | $\mathbf{+0.0000}$ |
| 3 | $5/9 = 0.5556$ | $5/16 = 0.3125$ | yes | $+0.0556$ |
| 4 | $7/12 = 0.5833$ | $3/10 = 0.3000$ | yes | $+0.0833$ |
| 6 | $11/18 = 0.6111$ | $2/7 = 0.2857$ | yes | $+0.1111$ |
| 20 | $13/20 = 0.6500$ | $11/42 = 0.2619$ | yes | $+0.1500$ |

**The floor.** The harmonic-plus-correction cost is $M + 2N/M$, minimised at $M = \sqrt{2N}$ with value
$2\sqrt2\sqrt N$ (sympy): **$c \ge 1/2$ in this architecture, whatever the locator does**, because
$2N/M$ is the *output size*. Hence:

> **$c^{\ast}(2) = 1/2$ is exactly the floor, so the $d=2$ rung can at best tie $Y^{1/3}$, never beat
> it, even with location for free.** Section 270 found $d=2$ break-even by optimisation; this says why.

And for $d \ge 3$ the target is *weaker than the brief stated*: not $\ell^{1/2-\varepsilon}$ but
$\ell^{5/9}$ at $d=3$, i.e. $\ell^{0.0556}$ of slack **above** the output size. The brief's
$\ell^{1/2-\varepsilon}$ was the third wrong requirement in this chain (268 said $\ell^{1-\varepsilon}$,
270 said $\ell^{1/4}$ for the batch); all three came from reading a different term as binding.

## 2. Attack (a): enumerate $u$ — complete, and never sublinear (P2, P3, P4)

Completing the square with $s = 2At+B$, $D = B^2-4AC$ gives the exact integer identity
$s^2 - D = 4A(At^2+Bt+C)$, hence
$$s^2 \;=\; D + 4Aq\,u + 4A\,r, \qquad u = (At^2+Bt+C)\ \mathrm{div}\ q,\ \ r = (At^2+Bt+C) \bmod q .$$
**P8 re-verified independently of h223:** $3907$ cases over both runs, **$0$ failures**.

So the solutions are found by enumerating $u$, taking one integer square root, and stepping the
progression $s \equiv -B \pmod{2A}$ once — $O(1)$ per $u$, and **complete by construction**, since
every solution's $u$ lies in the enumerated range. Measured ([`nondegen.py`](nondegen.py), generic
pieces $Y = 10^k+7$, $x_0 = \lfloor Y^\theta\rceil+1$):

| $Y$ | $\theta$ | $\ell$ | $M$ | $U$ | $U/U_{\rm pred}$ | $U/\ell$ | $Y/x_0^2$ | true | misses | false pos. | density |
|---|---|---|---|---|---|---|---|---|---|---|---|
| $10^8{+}7$ | 0.42 | 65 | 8 | 1188 | 0.960 | 18.28 | 19.04 | 23 | **0** | **0** | 0.0194 |
| $10^8{+}7$ | 0.50 | 464 | 21 | 445 | 0.959 | 0.96 | 1.00 | 60 | **0** | **0** | 0.1348 |
| $10^{10}{+}7$ | 0.42 | 184 | 13 | 7203 | 0.983 | 39.15 | 39.81 | 27 | **0** | **0** | 0.0037 |
| $10^{10}{+}7$ | 0.50 | 2154 | 46 | 2110 | 0.980 | 0.98 | 1.00 | 127 | **0** | **0** | 0.0602 |
| $10^{12}{+}7$ | 0.50 | 10000 | 100 | 9903 | 0.990 | 0.99 | 1.00 | 279 | **0** | **0** | 0.0282 |
| $10^{14}{+}7$ | 0.50 | 46415 | 215 | 46202 | 0.995 | 1.00 | 1.00 | 627 | **0** | **0** | 0.0136 |

**P2 holds:** $U/U_{\rm pred} \in [0.959, 0.995]$ against the registered $[0.8,1.25]$, and
$U/\ell = Y/x_0^2$ to within $4$ % at every scale. **P3 holds exactly: $0$ misses and $0$ false
positives everywhere** — attack (a) is a *complete* locator, not a superset (contrast h225's
$0$–$10$ % miss rate and h227's shipped-nothing). **P4's factor clause holds** (ratios $0.97$–$1.47$,
registered within a factor 2) and **its numeric clause fails**: the density is $0.0602 > 0.05$ at
$(10^{10}, 0.5)$.

**Why it is never sublinear.** $u$ runs over the integers crossed by $P$ on the piece, i.e. the
*wraps*, and $P$ falls by $\approx \ell\,Y/x_0^2$ across it:
$$U \;=\; \ell\,\frac{Y}{x_0^2} \;=\; (Y/x_0)^{2/3} \quad (d=2), \qquad \frac{U}{\ell} = \frac{Y}{x_0^2} \ge 1 \text{ on the band},$$
with equality only at $x_0 = \sqrt Y$. So the $u$-enumeration costs **exactly the scan** at the band
top and $18$–$39$ times more at $\theta = 0.42$: $c = 1 + \log(Y/x_0^2)/\log\ell \ge 1$. This is the
sieve the quadratic sieve performs, and the two enumerations available — over $t$ (cost $\ell$) and
over $u$ (cost $\ell Y/x_0^2$) — are the only complete ones known here.

## 3. Attack (b) excluded: no form, and no complete period (P5)

Two independent reasons.

* **There is no binary quadratic form.** The condition is $s^2 - 4Aq\,u \in I$ with $|I| = 4Aq/M$:
  **linear in $u$**, hence a congruence $s^2 \equiv D + w \pmod{4Aq}$, not a form $as^2+bsu+cu^2$.
  Class-group arithmetic (Gauss composition, Shanks) acts on forms; there is no form to act on.
  h222's class-number machinery enters through $\sum_{t<q}\lfloor at^2/q\rfloor$, a *complete* sum.
* **The piece is nowhere near a complete period.** Measured $\ell/q = \ell/x_0^3$:
  $5.40\cdot10^{-9}$, $4.64\cdot10^{-10}$, $4.62\cdot10^{-11}$, $2.15\cdot10^{-12}$,
  $1.00\cdot10^{-14}$, $4.64\cdot10^{-17}$ — all below the registered $10^{-5}$ and falling like
  $x_0^{-5/3}$. A ladder piece sees a $10^{-17}$ fraction of the period; Dirichlet's formula needs
  all of it. **This is h222's "wrong regime" verdict reproduced from the other side** — h222 showed
  no full period *fits* in a piece; here the piece covers none of one.

## 4. Attack (c) buys nothing (P6, derivation)

$4Aq = 4Yx_0^3$ and $x_0$ is ours to choose, so the modulus can be made fully factored. It does not
help: CRT splits $\mathbb Z/4Aq$ into coordinates, but **an interval is not a product set in CRT
coordinates**, so the window condition does not factor. And meet-in-the-middle on $s = s_1 + Gs_2$
fails because $s^2 = s_1^2 + 2Gs_1s_2 + G^2s_2^2$ carries the **cross term** $2Gs_1s_2$: baby-step
giant-step needs $f(s_1) + g(s_2)$, and the bilinear term couples the halves. Both are the classical
obstructions to "square in a short interval modulo $N$"; neither is specific to our parameters.

## 5. The mechanism: three-distance has no degree-2 analogue (P7)

This is the answer to *why* $d=1$ is polylog and $d=2$ is not, and it is a two-line measurement.
On the same piece and the same modulus $q = x_0^3$, compare the sorted residues of the **linear**
Taylor part $(Bt+C) \bmod q$ with the **quadratic** $(At^2+Bt+C) \bmod q$, counting distinct integer
gap lengths on the circle:

| $Y$ | $\theta$ | $N$ | distinct gaps, linear | distinct gaps, quadratic | quad$/N$ |
|---|---|---|---|---|---|
| $10^8{+}7$ | 0.42 | 65 | **3** | 65 | 1.000 |
| $10^8{+}7$ | 0.50 | 464 | 2 | 459 | 0.989 |
| $10^{10}{+}7$ | 0.42 | 184 | **3** | 184 | 1.000 |
| $10^{10}{+}7$ | 0.50 | 2154 | 2 | 2137 | 0.992 |
| $10^{12}{+}7$ | 0.50 | 10000 | 2 | 9952 | 0.995 |
| $10^{14}{+}7$ | 0.50 | 46415 | 2 | 46305 | 0.998 |

Growth on one piece ($Y = 10^{14}+7$, $N = 64 \dots 32768$): gaps$/N = 1.000$ throughout, slope
$\mathrm{d}\log(\#\text{gaps})/\mathrm{d}\log N = \mathbf{0.9998}$ against the registered $[0.8,1.2]$;
three-distance would give slope $0$. **P7 holds.**

The three-distance theorem is exactly the structure Euclid exploits: with at most $3$ gap lengths, the
near-integer points of a linear form are an explicitly describable union of three progressions, found
in polylog. At degree $2$ **every gap is distinct**, there is no finite gap alphabet, and no analogous
description exists. In one line:

> 49's barrier is that $\{P(t)\}_{t<N}$ has $\Theta(N)$ distinct gaps at degree 2 and at most 3 at
> degree 1; the ladder needs the degree-2 set described in $\ell^{c}$, $c<5/9$, and the only known
> descriptions are the two complete enumerations of §2, both $\ge \ell$.

**My own error, recorded.** The first run ([`gaps.py`](gaps.py), [`gaps.json`](gaps.json)) used
$Y = 10^k$ and $x_0 = 10^{k/2}$, where $x_0^2 \mid Y$, so $B = -Yx_0 \equiv 0$ and $C = Yx_0^2 \equiv 0
\pmod{q}$: the linear part **vanishes identically** and the "quadratic" degenerates to $Yt^2 \bmod q$.
That run showed the linear count as $1$ (not $3$) and the quadratic ratio *falling* $1.000 \to 0.037$,
and I would have reported a spurious sub-linear gap count. The degenerate linear count of $1$ is what
exposed it. [`nondegen.py`](nondegen.py) repeats everything with $Y = 10^k+7$, $x_0 = \lfloor Y^\theta\rceil+1$;
§2's conclusions are unchanged by the degeneracy, §5's are reversed by it.

## 6. The located set and the near-divisors of $Y$ ([`neardiv.py`](neardiv.py))

The near-integer points of $P$ and the genuine near-divisors $\{t : \|Y/(x_0+t)\| < 1/M\}$ have
**the same count to $3$ %** (e.g. $627$ against $624$ at $10^{14}$) but are **different sets**:
overlap/near-divisors $= 0.583, 0.448, 0.444, 0.436, 0.421$ and Jaccard $0.42 \to 0.27$, drifting
down with scale. So the honest statement of the equivalence is *same shape and same size, not the same
instance*: a sublinear locator would enumerate objects of exactly the kind idea 20 and Lemma E1
describe, which is idea 50's self-similarity one level down — but it is not literally a near-divisor
enumerator, and a claim that it is would be wrong.

## 7. Out of scope, and it re-prices the ladder ([`floordiff.py`](floordiff.py), [`reprice.py`](reprice.py))

The $0.42$ overlap above has a cause worth stating, because it is not about location at all. The piece
length $\ell_d$ is defined by *Taylor error $< 1$ at the far end*. But exactness of
$\sum\lfloor Y/x\rfloor$ needs $\lfloor P(t)\rfloor = \lfloor Y/(x_0+t)\rfloor$, which fails whenever
the error straddles an integer. With error $\approx (t/\ell)^{d+1}$ and equidistributed fractional
parts the expected mismatch fraction is $\int_0^1 u^{d+1}\mathrm{d}u = 1/(d+2)$:

| $Y$ | $\theta$ | $d$ | $\ell$ | mismatches | fraction | $1/(d+2)$ |
|---|---|---|---|---|---|---|
| $10^{10}{+}7$ | 0.42 | 2 | 184 | 49 | 0.266 | 0.250 |
| $10^{10}{+}7$ | 0.50 | 2 | 2154 | 531 | 0.247 | 0.250 |
| $10^{12}{+}7$ | 0.50 | 2 | 10000 | 2474 | 0.247 | 0.250 |
| $10^{14}{+}7$ | 0.50 | 2 | 46415 | 11556 | 0.249 | 0.250 |
| $10^{12}{+}7$ | 0.50 | 3 | 31622 | 6177 | 0.195 | 0.200 |
| $10^{14}{+}7$ | 0.50 | 3 | 177827 | 35087 | 0.197 | 0.200 |

**Three digits, derived not fitted.** So a piece at Taylor error $<1$ carries $\Theta(\ell)$ floor
mismatches — a *third* correction set, larger than both the $M$ harmonics and the $2\ell/M$
near-integer points, and enough on its own to force $c = 1$. The fix is to define pieces by error
$< 1/M$, i.e. $\ell = (x_0^{d+2}/(YM))^{1/(d+1)}$ with $M = \sqrt\ell$, which gives $\ell = Y^{d/(2d+3)}$
and, at the dominant scale $x = \sqrt Y$, a total

$$Y^{\frac{d+3}{2(2d+3)}} \;=\; Y^{5/14},\, Y^{1/3},\, Y^{7/22},\, Y^{4/13},\, Y^{3/10},\dots$$

at $d = 2,3,4,5,6$. **The break-even degree moves from $2$ to $3$, and $d \ge 4$ is needed to beat
$Y^{1/3}$** — on top of needing a non-linearising locator at $c < c^{\ast}(d)$ and a polylog degree-$d$
exponential-sum primitive (Hiary's theta algorithm is quadratic; higher degree is *recall* and
unverified here — no network was used and `references/` holds nothing on it). This is a
dominant-scale derivation, not a full re-optimisation over the cut $z$, and sections 266/268/270 own
that accounting; it is flagged here, not claimed as theirs corrected.

## 8. Registered scoring

**Hold:** P1 (exactly, and it is the finding), P2 ($0.959$–$0.995$ against $[0.8,1.25]$), P3
(**$0$ misses, $0$ false positives, cost $= U$**), P5 (both clauses), P7 (on generic pieces, slope
$0.9998$), P8 ($3907$ cases, $0$ failures). **P4 split:** the factor-2 clause holds (ratios
$0.97$–$1.47$), the "$<0.05$ for $Y\ge10^{10}$" clause **fails** ($0.0602$). **P6:** derivation only,
as registered, no numeric clause.

**Own errors.** (i) The first locator scanned the $s$-interval, which is $\approx 9\cdot10^{11}$ wide
while the progression modulus $2A = 2Y$ is wider still — it had to step the progression arithmetically;
killed at 120 s and rewritten. (ii) The degeneracy of §5's first run, above. (iii) My P7 prediction
said "$>0.1N$ and slope in $[0.8,1.2]$"; on the degenerate run the ratio fell to $0.037$, below my own
threshold, and only the generic re-run vindicated the prediction — the registered form was right but
I nearly refuted it with a bad instance.

## 9. Where 49 stands

No point. Location is still $\ge \ell$ by every complete method known here, so the assembled rung is
$Y^{1/3}$ at best — and by §1 the $d = 2$ rung cannot beat $Y^{1/3}$ at all, while by §7 the
break-even degree is really $3$. What tonight's chain has produced is a target that is finally stated
in its own terms: **describe $\{t<\ell : \|P(t)\| < 1/M\}$ for a quadratic $P$ in $\ell^{5/9}$**, where
the degree-1 case is polylog *because* of a three-gap alphabet that degree 2 does not have. The two
complete enumerations are the scan ($\ell$) and the wrap enumeration ($\ell Y/x_0^2$); lattices
(h223), continued-fraction sharing and hierarchical merging (h227), class groups and CRT/meet-in-the-middle
(here) are each excluded at a premise rather than by a loss of constants. Score stays **47**.
