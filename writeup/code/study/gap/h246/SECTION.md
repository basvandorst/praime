## 289. Idea 21 (the class-number face of the quadratic piece): **Theorem CN**, a barrier for point 50 that **cannot bind point 49** — for two independent reasons, and the Shanks exponent does not matter

Idea 21 asks for this face as a theorem, with the trade computed, and proposes the conditional
barrier "under class-group hardness the generic degree-2 rung is infeasible". The theorem is
already available (**Proposition 7**, sections 265 and 285: $h(-p) = \chi(a)[S(a,p) -
a(p-1)(2p-1)/6 + (p-1)/2]$ for $p \equiv 3 \bmod 4$, re-verified here on 56 further $(p,a)$
pairs with $h$ from my own **reduced-form counts** and 0 failures: $S(1,1091) = 395687
\Rightarrow h(-1091) = 17$, $S(1,10091) = 33932709 \Rightarrow h(-10091) = 39$). What was open
is the single line in which section 265 claims the barrier does not reach point 49, which is
exactly what idea 21 denies. **Section 265 is right, and idea 21's expectation that "the
ladder's $Y^{1/4}$ is not free" is refuted.**

**1. Theorem CN, with its hypothesis in the open.** If $\mathcal A$ computes
$\sum_{t<q}\lfloor at^2/q\rfloor$ exactly in time $T(q)$ for prime $q \equiv 3 \bmod 4$ and
$\gcd(a,q)=1$, then $h(-q)$ follows in $T(q) + O(\log^{O(1)}q)$ — one floor sum and one
Legendre symbol. So if class numbers need $q^{c-o(1)}$ classically, then $T(q) \ge q^{c-o(1)}$.
The hypothesis is a **full period of a prime denominator $\equiv 3 \bmod 4$**, and nothing
beyond it carries to a general piece: composite $q$ gives $H \ne h$ (all 345 composite
$q \equiv 3\,(4)$ below 2000, section 285) and $q \equiv 1 \bmod 4$ degenerates to a polynomial.
**Direction**, since a barrier stated backwards is worthless: the identity gives *floor sum
$\Rightarrow$ class number*, so class-group hardness forbids a fast **full-period** floor sum —
not a fast partial sum, and not a fast $V(Y)$ that never forms an exact piece sum.

**2. Reason 1: the hypothesis is unsatisfiable inside a ladder piece (measured, no model).**
A degree-2 piece at $x_0$ has $\alpha = Y/x_0^3$ and $\ell = (x_0^4/Y)^{1/3}$; Theorem CN needs
$q \le \ell$ (a period inside the piece) *and* the same floors as $\alpha$ on the piece. Let
$q_{\rm zero}$ be the least convergent denominator of $\alpha$ with $\lfloor (a/q)t^2\rfloor =
\lfloor \alpha t^2\rfloor$ at **every** $t \le \ell$, in exact integers:

| $Y$ | pieces | $q_{\rm zero} > \ell$ | min ratio | median ratio | median $\log q_{\rm zero}/\log \ell$ | median $\ell$ |
|---|---|---|---|---|---|---|
| $10^8$ | 50 | **100 %** | 2.52 | 8.79 | 1.414 | 219 |
| $10^{10}$ | 50 | **100 %** | 2.60 | 19.51 | 1.450 | 882 |
| $10^{12}$ | 50 | **100 %** | 7.96 | 47.43 | 1.449 | 4465 |
| $10^{14}$ (held out) | 40 | **100 %** | 4.92 | 102.25 | 1.462 | 18002 |

The period is 8.8 to 102 times the piece meant to contain it and the gap **widens like
$\ell^{1/2}$** ($0.59$–$0.76\sqrt\ell$); the minimum over 190 pieces is 2.52, never near 1. A
piece is never a full period, by a power.

**3. Reason 2: even granting the hypothesis, a class-number cost per piece is absorbed.** In
idea 21's own accounting (pieces at Taylor error 1, $\ell = (x^4/Y)^{1/3}$, bottom $z = Y^{1/4}$,
per-piece cost $\ell^\kappa$), each dyadic block contributes $x\,\ell^{\kappa-1} =
x^{(4\kappa-1)/3}Y^{(1-\kappa)/3}$ — bottom-dominated below $\kappa = 1/4$, top-dominated above:

$$T(\kappa) = Y^{\max\left(\frac14,\ \frac{2\kappa+1}{6}\right)}.$$

| $\kappa$ | 0 | 1/5 | 1/4 | 1/3 | 1/2 | 3/5 |
|---|---|---|---|---|---|---|
| fitted, $Y = 10^8\dots10^{14}$ | 0.2582 | 0.2763 | 0.2837 | 0.2991 | 0.3398 | 0.3689 |
| closed form | 1/4 | 1/4 | 1/4 | 5/18 | 1/3 | 11/30 |

Beating $Y^{1/3}$ needs only $\kappa < 1/2$ (measured threshold $\kappa^\ast = 0.476$), and
both candidate exponents sit far below. Charging even the **true** discriminant size
$q \asymp \ell^{1.45}$ from item 2 gives $\kappa_{\rm eff} = 0.3625$ unconditionally and $0.29$
under ERH, i.e. totals $Y^{0.288}$ and $Y^{0.263}$ — still under $Y^{1/3}$. The pieces that
would be charged a class number are the short ones at the bottom, and short pieces are cheap.
Degree 2 stays impossible for the reasons already proved (Propositions 2–4: $\Theta(\ell)$ floor
mismatches, the output floor $C = \max(1/2,c_L)$, the domain pinning $xA_2^{1/3} = Y^{1/3}$);
what this corrects is the **attribution** — class numbers are not what kills the rung.

**4. The Shanks discrepancy: resolved, then made irrelevant.** *Recall only.* Both figures are
Shanks': $O(D^{1/4+\varepsilon})$ unconditionally and $O(D^{1/5+\varepsilon})$ under ERH, so
idea 21 (which quoted $1/5$) and section 285 (which quoted $1/4$) are both right. It does not
matter: both are powers, so point 50's barrier holds either way; both are below every threshold
of item 3, so point 49's barrier fails either way. **The verdict is identical under both
readings**, which is why it does not rest on a remembered exponent. Quantum algorithms
(Hallgren, *recall*) void the barrier entirely, as class numbers are then polynomial.

**Registered clauses that failed.** **P3 refuted, against my own dichotomy**: the
$\varepsilon\ell^3$ mismatch law is wrong by factors 31, 66, 132, decaying like $\ell^{-1/2}$
(fitted $-0.506$), because the approximant's fractional parts sit on a lattice of spacing $1/q$,
so no mismatch is possible until $\varepsilon t^2 \gtrsim 1/q$ — faithfulness is *easier* than
the clause assumed, which is why item 2 was redone with no model. **P4 failed in three of four
clauses**, all marginal and all in one direction (0.2763 at $\kappa = 1/5$ against
$0.250 \pm 0.020$; 0.2837 at $1/4$ against $0.250 \pm 0.025$; $\kappa^\ast = 0.476$ against
$0.500 \pm 0.020$; only $\kappa = 1/2$ held): the closed form is confirmed in shape but the bars
were too tight at $Y \le 10^{14}$, since the drift is already $+0.008$ at $\kappa = 0$ where the
answer is $1/4$ by construction, and worst in the crossover. Only the ordering
$\kappa < \kappa^\ast$ is used. **P6 failed marginally**: median $h(-q_f) = 88$ at $Y = 10^{10}$
against a registered $>100$. **P1, P2, P5 held**, P5 held out after the verdict was fixed.
**Owed:** the exponent $1.45$ is measured at four scales, not derived — P3's failure killed my
derivation of it and I have no replacement; nothing above depends on its value, only on
$q_{\rm zero} > \ell$.
