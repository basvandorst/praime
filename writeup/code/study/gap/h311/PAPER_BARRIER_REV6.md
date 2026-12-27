# What a polylog prime counter would have to do: the barriers, with their proofs

> **Proposed revision 6, not the paper.** This is a parallel draft of
> [`../../notes/PAPER_BARRIER_27DEC.md`](../../notes/PAPER_BARRIER_27DEC.md) for Bas to diff and
> adopt or reject; that file is his and was not edited. It began as a byte-for-byte copy
> (md5 `203969d2d47a77fd5ebd866153d58ec5`) of
> [revision 5](../h306/PAPER_BARRIER_REV5.md) (§351), which began from
> [revision 4](../h303/PAPER_BARRIER_REV4.md) (§348), which began from
> [revision 3](../h292/PAPER_BARRIER_REV3.md) (§336) — a file whose own preamble still reads
> "Proposed revision 2" and contains no occurrence of the string "revision 3", so revisions 2 and 3
> are indistinguishable by their headers and must be told apart by their paths (found by revision 4's
> author, §348; fixed here only for this revision, since the earlier files are not mine to edit) —
> which began from
> [revision 2](../h286/PAPER_BARRIER_REV2.md) (§330) and that from
> [revision 1](../h279/PAPER_BARRIER_REV.md) (§323). It carries the work of 27 December 2026
> (sections 277–355 of [`../../notes/GAP_25DEC.md`](../../notes/GAP_25DEC.md)), which the paper
> predates. Every claim cites the section it comes from; everything load-bearing is re-derived here
> and the results are in [`CHECKS6.md`](CHECKS6.md), [`CHECKS5.md`](../h306/CHECKS5.md) and [`CHECKS4.md`](../h303/CHECKS4.md), with earlier revisions' in
> [`../h292/`](../h292), [`../h286/CHECKS2.md`](../h286/CHECKS2.md) and
> [`../h279/CHECKS.md`](../h279/CHECKS.md). The change list against revision 5 is
> [`CHANGES6.md`](CHANGES6.md); revision 5's against revision 4 is
> [`CHANGES5.md`](../h306/CHANGES5.md); revision 4's against revision 3 is
> [`CHANGES4.md`](../h303/CHANGES4.md). [`CHANGES6.md`](CHANGES6.md) opens with a one-line
> statement of what each of revisions 1–6 is, since the files cannot all be told apart by their
> headers.
>
> *A note for the diff:* **revision 3 never renamed its own header** — that document self-identifies
> as "Proposed revision 2" and contains no occurrence of the string "revision 3", so revisions 2 and
> 3 are indistinguishable by their preambles (found by revision 4's author, §348). Revision 5 fixed
> this for itself and set out the lineage; this revision's own header says "revision 6". The earlier
> files are not mine to rename.
>
> **Revision 6 exists because the hypothesis revision 5 installed is not the one the proof consumes.**
> §350 landed after revision 5 was finalised (its own closing note says so) and shows that Theorem N
> never uses the pointwise bound K$'$ at all: the weight $W$ is spread **uniformly across dyadic
> octaves**, so what Cauchy–Schwarz consumes is a **mean square per octave**, which §350 proposes as
> **Hypothesis K$''$** and measures true at a stable constant $\approx1.4$. K$''$ is implied by K$'$,
> implies point 48, and is strictly weaker. In the same hour §353 independently replicated §347's
> refutation in every number and **withdrew the argument for its first clause**: K's left side is the
> true harmonic $T_m$ only for $m \le 3$, so §347's flatness measurement at $m \le 2000$ cannot be
> what refutes K — its weight-collapse item can, and alone suffices. Both changes are strict
> improvements: the hypothesis got weaker, and part of it became a **theorem** (§350 item 3: the full
> interval satisfies the pointwise bound provably, by the second-derivative test, for $m = Y^{o(1)}$).
> The whole difficulty is now localised in a single object, the indicator $1_N$. See §§5.1d and 5.1e.
>
> **Two further sections landed while this revision was drafting, and both are folded in.** §355
> attacked K$''$ adversarially: **it survives every attack**, but its stated $M_0$ was undefined and
> the bound is false above $M \approx 2|N|$, and the constant $1.4$ is a genuine **off-diagonal**
> excess over a null of $1$ rather than the Rayleigh restatement §350 gave for it — which also
> withdraws a sentence of this revision's own first draft. §354 asked whether K$''$ can be proved by
> counting pairs: **no, by pigeonhole rather than by measurement**, so *every proof of K$''$ must
> exhibit cancellation inside a Dirichlet kernel*; and it **locates** the off-diagonal excess in
> cross-passage pairs at the Farey-cell scale $d^{\ast} = 0.74\,\ell$. The open problem is now
> bounded on both sides — not by cutting $N$ up, not by expanding its indicator, not by counting its
> pairs.
>
> **Revision 5 existed because §347 refuted the hypothesis on which this paper rested point 48.**
> Revision 4 was drafted in parallel with that section and does not contain it; its own closing note
> that "Hypothesis K's measured evidence has now gone three revisions without being rebuilt" is
> answered — the evidence was rebuilt, and **the hypothesis did not survive it**. K asserted decay in
> $m$; **K's own weight ceases to represent the sum beyond $|m| = m^{\ast} = 2$–$4$**, so outside
> that range K was not a statement about the narrow-passage sum at all, and that alone refutes it.
> (The true harmonics are also flat in $m$ out to $m = 2000$ and sit near the random-phase floor, but
> §353 shows **that measurement cannot carry the refutation**, since it lies entirely outside the
> range where K's left side and $T_m$ agree; see §5.1d item 0.) The repair, **Hypothesis K$'$**
> ($\sup_m|T_m| = Y^{1/4+o(1)}$: square-root cancellation in $x$, not decay in $m$), carries point 48
> with $Y^{1/12}$ to spare up to a logarithm — **but only with $\varepsilon$ quantified universally**,
> which §347's existential phrasing does not do: a single $\varepsilon \ge 1/12$ satisfies its
> statement and breaks its conclusion. That correction is this revision's; see §5.1d. A seventh
> limits axis is added for the failure mode.
>
> **Revision 4 existed because six sections landed after revision 3 was written**, and three of them
> changed its most prominent claims. §343 shows that revision 3's "**reachable by nothing known**" is
> a **regression** on a correction §284 had already made: every known exponent pair applies to
> Hypothesis K's sum and every one falls short, Bombieri–Iwaniec included and worst of the modern
> ones, with the obstruction relocated to the weight's total variation. §§342 and 344 replace the
> $(k,j)$ residual with an exact Bernoulli law (Proposition R, Corollary B, Proposition BC) and
> **dissolve the super-cancellation** two sections had carried, as a median statistic read against a
> mean-scaled null. §345, refereeing the evening's five propositions, finds four complete and one
> stronger than its author's phrasing, corrects §340's limiting constant to
> $4\zeta(-\tfrac12)(2^{-1/2}-2)+2-2\sqrt2$, and corrects the evening's own headline: "every degree
> of freedom is priced, **and each is a constant**" is wrong on two of its four entries. §§338 and
> 340 add the exact-polynomial-partition class, which costs $\Theta_d(\sqrt Y)$ — a factor $Y^{1/6}$
> *above* the baseline. §341 closes the four reading debts, three of them with corrections, and the
> twisted-divisor-sum debt closes **in the negative**. All six are folded in.

**In short.** Counting primes or divisors below $Y$ exactly is done today in $Y^{1/3+o(1)}$ by hull
or Farey methods, and in $Y^{9/28+o(1)}$ by one published method that factors integers centred on
$Y$. Raising the degree of the local approximation from $1$ to $d$ was the natural route to
$Y^{1/(d+2)}$. Five statements close it: the piece count in the degree-$d$ model is $\gg
Y^{1/(d+2)}$, so polylog needs degree $\gg \log Y/\log\log Y$; a piece cut at Taylor error below
$1$ miscounts the floor on a fraction $1/(d+2)$ of its length; the per-piece exponent is forced to
$\ge 1/2$ by the cost of **enumerating** the exceptional points — an output-size reading of this
floor is withdrawn in §7.1 — which makes degree $2$ impossible and degree $3$ a knife-edge;
the sub-piece architecture cannot operate below $x = Y^{1/3}$, where the second difference of $Y/x$
reaches $1$; and the gap alphabet of the degree-$2$ near-integer set has size $\Theta(\ell)$ against
three at degree $1$, which is what Euclid exploits. The first and third of these are **reached
independently from the dual side**: the published $N^{9/28}$ algorithm's curvature requirement is
**the same rational function of the degree** as our table, and its own table exponent is triangular
in the degree, so two independent caps bound it (§315). Neither derivation is evidence for the
other — Li constrains the curvature of a dual phase and we constrain a primal piece count — but that
two unrelated routes reach the same cap shows **the cap is not an artefact of one route's modelling
choices**. On the analytic side the
random-sign null that blocks every pointwise bound is forced by $\int_0^1 B_2 = 0$, and the moment
cap behind it is sharp for every method that uses the weights only through their absolute values.

Four things are new since the 26 December version and they change the paper's shape. **The
self-similarity face is a theorem** (Theorem SS, §314, refereed in §325), with the taper in the
statement: the exceptional set of an $M$-truncated method is the shell of a longer window with
half-length $x/M$ *at* $x$, and the fixed point sits at window length exactly $Y^{1/4}/\sqrt2$.
*The wall is a property of rounding, not of the hyperbola* — unconditionally, because
$\mathrm{ND}(Y,M)$ is **defined** by the rounding tolerance; and *within the approximate-and-round
model, and for a polylogarithmic target cost, the only escape it permits is exactness rather than
finer approximation*. That pair of sentences is the paper's thesis, and the second half is
model-internal (§325, O2/O3).

**The barrier case has one hole, and it is two objects rather than four.** Above the balance point
the whole correction collapses to a summary: the near-integer term to the signed count $\Delta$
(Theorem BR, §316; threshold $2\sqrt\ell$, derived in §7.1 from the *centred* remainder of Proposition BR4, with one measured input and one named exception) and the floor-mismatch term to the plain count
$(-1)^{d+1}|F|$ (Proposition BR2, §327). Neither is forbidden by output size, neither is fast by any
of the five routes priced, and neither is bounded from below (§§318, 321) — but **$|F|$ is not a
second unknown**: by Proposition F1 (§331) it *is* the piece, given the quadratic floor-sum primitive
(H1), so the open edge is $\Delta$ **together with** (H1)/(H2), the two objects §298 already names.
**Two of the floors are derived at the mean count rather than pointwise, and that is a direction error
rather than a quantifier error** (§329, Lemma CC); what repairs them is concentration, and they hold
pointwise with their exponents and a factor $1-O(Y^{-1/8})$ in place of their constants.
And **the hardness is created by the project's own rule**, not by the problem: three independent
sections show that a method permitted to test candidates, or to be wrong, walks under the $x^{1/3}$
wall (§§305, 306, 311).

## The question

Two targets are open in this project's scale (sections 1–246 of [GAP_25DEC.md](GAP_25DEC.md)).

**(49)** A procedure for the parity of the primes in a short window costing less than $Y^{1/3}$, or a
lower bound of $Y^{1/3}$ in a uniform integer model with floor.

**(50)** The same in time polynomial in $\log Y$.

Both were pursued through the *degree ladder*: approximate $Y/x$ on a piece by a Taylor polynomial of
degree $d$, sum the floors of the polynomial by a fast primitive, and correct the few places where
the polynomial and the hyperbola disagree. Idea 17 of [IDEAS_50_26DEC.md](IDEAS_50_26DEC.md)
predicted cost $Y^{1/(d+2)}$, with $d = 1$ the known wall $Y^{1/3}$ and $d \to \infty$ polylog.

This note assembles what 26 and 27 December 2026 established about why that does not work, and what
the analytic side of the companion problem (the vertex count at *every* $Y$, point 48) runs into. It
is a barrier paper: its value is that each statement is either proved or labelled with the status it
actually has, and that its retractions are visible. Nothing here is a new algorithm. The companion
manuscript [PAPER_HULL_26DEC.md](PAPER_HULL_26DEC.md) proves the positive results on the vertex
count and is not repeated.

Notation follows the companion: $\gamma_x = Y/x^3$, $\alpha_x = \{Y/x\}$, $\beta'_x = \{Y/x^2\}$,
$K_0 \asymp Y^{1/6}$ the Farey cell scale, $\mu(Y) = c'Y^{1/3}\ln(A/z)$ with $c' = 2^{4/3}I/\pi^2 =
0.692543\ldots$, and $\psi(u) = \{u\} - 1/2$. A *piece* is a maximal interval of integers carrying
one polynomial; $\ell$ is its length, $M$ the number of harmonics used, $\ell_d(x) =
(x^{d+2}/Y)^{1/(d+1)}$. $A = \lfloor\sqrt Y\rfloor$.

## 0. What the rule contributes, stated before the barriers

The project's rule forbids testing the candidates and forbids gambling on the output. Three
independent sections now show that **both clauses are load-bearing, and that the $x^{1/3}$ wall is a
wall relative to the rule rather than a cost wall**. This belongs at the front, because a reader who
takes the barriers below for statements about the difficulty of the *problem* will misread all of
them.

- **Testing.** In $\mathbb F_q[t]$, irreducibility is decided in $\mathrm{poly}(n,\log q)$ and the
  irreducibles have density $1/n$, so scanning in lexicographic order finds the next irreducible in
  polylog of the $q^n$ search space; in $\mathbb Z$ the same holds with AKS. **In both worlds the
  hardness is created entirely by the no-testing rule** (§305, which draws the consequence that no
  unconditional lower bound for a lex-next-irreducible procedure can exist).
- **Superposition queries.** Allowing bounded error and not counting a superposition query as
  testing, Grover bisection over a gap bound $G = p^{0.525}$ costs $(2+\sqrt2)\,p^{0.2625} =
  3.4142136\,p^{0.2625}$ — **below the project's own $x^{1/3}$** (§306; the composition constant
  $2+\sqrt2$ re-derived in `CHECKS.md`). Whether a superposition query counts as testing is a rule
  question for Bas (idea 48); §306 shows both readings score zero *under the present rule*, so
  nothing waits on it, but the combination "superposition permitted **and** gambling permitted" beats
  $x^{1/3}$ and should be excluded in writing.
- **Wrong answers.** Theorem ND3 and the near-divisor count charge for *resolving* points that a
  Monte Carlo method may skip, so they stop exactly at the boundary of the no-gambling rule (§311).

None of this weakens the barriers; it fixes what they are barriers *to*. Everything below is a
statement about exact, candidate-free computation.

## What is proved

| # | statement | status | section |
|---|---|---|---|
| 1 | degree-$d$ piece count $\ge Y^{1/(d+2)}/(W_d+1)$ | **proved** | 261 |
| 2 | a piece at Taylor error $<1$ miscounts the floor on a fraction $1/(d+2)$ | **derived + measured** | 272, 273 |
| 3 | per-piece exponent $C = \max(1/2, c_L)$; table $T(d,C)$; $T(d,1) = Y^{1/2}$ | **proved** (closed form + optimiser); the floor is an **enumeration** floor — the output-size justification is withdrawn for **both** $\Theta(\ell/M)$ terms, at both cuts and every degree | 273, **316** |
| 4 | the sub-piece architecture cannot operate below $x = Y^{1/3}$ | **proved** | 270 |
| 5 | gap alphabet $3$ at $d=1$, $\Theta(\ell)$ at $d=2$ | **measured** | 272 |
| 6 | the square condition is an exact integer identity; the sieve locator is complete | **proved + measured** | 265, 272 |
| 7 | full-period quadratic floor sums give class numbers | **classical**, verified; exponents now corroborated from the literature | 265, **313** |
| 8 | the random-sign null is forced by $\int_0^1 B_2 = 0$ | **proved** | 271, 276 |
| 9 | the moment cap $s \le 3/2$ is sharp for coefficient-blind methods | **proved** | 248, 250 |
| 10 | the reassembly identity is algebraically vacuous | **proved** | 275 |
| 11 | $w_{\rm frag} \to 1$ | **derived**; measured input now has an error bar, and the missing side of the orders is the lower one, partly proved | 276, **320** |
| **12** | **Theorem SS: the exceptional set is the tapered shell of a longer window; fixed point $Y^{1/4}/\sqrt2$** | **(i) proved** (and is §293 item 3's ND2); **(ii) proved only in the mean over $Y$**, and proving it pointwise needs the theorem's own object (§325); **(iii) definitional** given the coupling $H = A/M$; **(iv) balance point sharp pointwise** (median $1.007$, IQR $\pm8$ %); **(v) constant intensity, clustered spacings, not Poisson** | **314**, **325** |
| **13** | **Theorem BR: at and above the balance point the near-integer repair is the single integer $\Delta$** — with the coefficient $(1-1/M)/2$ of Proposition BR4, not $1/2$ | identity **proved**; threshold $2\sqrt\ell$ **derived with one measured input** ($\rho \le 1.86$); **one exception**, the first piece of the band, removed in closed form | **316**, **326**, **332**, **333**, **334**, **335** |
| **14** | **Proposition R: no per-execution floor is moved by internal randomness** | **proved** | **311** |
| **15** | **Theorem S: a zero-based formula needs $T \ge (\pi/\ln2)(2N^{*}-1-D)$** | **proved** | **302** |
| **16** | **the degree is capped twice over: our table and Li's table are both $\to 1/3$** | **proved (exact rationals)**; reached independently from the dual side, so the cap is not an artefact of one route's modelling | **315**, **326** |
| **17** | **Proposition BR2: the floor-mismatch repair is the single integer $(-1)^{d+1}\lvert F\rvert$, at every degree and both cuts** | **proved** (constant sign of the Taylor error) | **327** |
| **18** | **Proposition R1: $\lvert\mathrm{ND}(Y,M)\rvert$ is exactly a sum of divisor counts over a window of length $2A/M$ around $Y$** | **proved** | **325** |
| **19** | **point 48 reduces to Hypothesis K$''$: $\sum_{m\sim M}\lvert T_m\rvert^2 \ll M\lvert N\rvert Y^{\varepsilon}$ per dyadic octave, with $\varepsilon < 1/6$ — weaker than K$'$ ($\sup_m\lvert T_m\rvert = Y^{1/4+o(1)}$, $\varepsilon < 1/12$), implied by it, and the form the proof consumes. The original Hypothesis K, which asserted decay in $m$, is **refuted** (§347, on its weight-collapse clause; §353 withdraws its flatness clause)** | **reduction proved** (chain K$'\Rightarrow$K$''\Rightarrow$N$\Rightarrow$48 in exact rationals, CHECKS6 C1–C3); **the hypothesis is a conjecture** — measured true at a constant $1.22$–$1.42$ at four scales and **surviving every attack of §355**, but with its constant a genuine $+40\%$ **off-diagonal** excess over the correct null of $1$, mechanism **located** ($+40\%$, carried entirely by cross-passage pairs at $d^{\ast} = 0.74\ell \asymp Y^{1/6}$), constant $1.26$–$1.52$ over ten $Y$ from $10^8$ to $10^{13}$ | **347**, **350**, **351**, **353**, **354**, **355** |
| **20** | **Proposition F1: $\lvert F\rvert = \sum\lfloor P_d\rfloor - \sum\lfloor Y/(x_0+t)\rfloor$, so modulo (H1) the mismatch count *is* the piece** | **proved** ($0$ failures of $87$ pieces) | **331** |
| **21** | **Lemma IO: a barrier against polylog-at-every-$Y$ needs the floor at infinitely many $Y$ only; Lemma CC: $\min_M$ is concave, so ND3 and §288.3 as derived bound the mean cost from *above*** | **proved**; repaired by measured concentration, $\mathrm{CV} \asymp Y^{-1/8}$ | **329** |
| **22** | **Proposition RL: a polynomial matching $\lfloor Y/x\rfloor$ on consecutive integers is integral at every integer, so run length $\le 1+1/\lVert\gamma\rVert$; the minimum exact-polynomial interval count is $\Theta_d(\sqrt Y)$, a factor $Y^{1/6}$ *above* $Y^{1/3}$** | **proved** (§345 finds it stronger than its original phrasing); constant $0.246671637$, with $K_1/\sum\lVert\gamma\rVert\to1$ measured not proved | **340, 345** |
| **23** | **Proposition R: along the band the sawtooth is sampled on a rotation, $r(h) = 6B_2(\{h\beta\})$, $\beta = \{Y/x^2\}$** | **proved** (Fourier series); lags $1$–$10$ reproduced with no free parameter, largest error $7\cdot10^{-5}$ | **342** |
| **24** | **Corollary B / Proposition BC: $\mathbb E\,r(1) = -1/4$ exactly on the band; on $(X,cX]$ it is $g(c) = 1-4/c+2/c^2+2/c^3$, minimised at $c^{\ast} = \tfrac12(1+\sqrt7)$ with $g = \tfrac{67}{27}-\tfrac{28\sqrt7}{27}$, so $g > -\tfrac12$ for every $c$ — no block gives a power saving** | **proved** | **342, 344** |
| **25** | **the exact block variance $V(\beta,n)$, in two equal closed forms; hence no residual super-cancellation anywhere — the factor $2.2$–$2.8$ is a median read against a mean-scaled null** | **proved + measured**; retires two earlier claims | **344** |
| **26** | **the full interval satisfies the pointwise bound: $\lvert\sum_{X<x\le2X}e(mY/x)\rvert \ll (\sqrt m + 1/\sqrt m)Y^{1/4}$, so K$''$ restricted to the interval is a theorem for $m = Y^{o(1)}$; the entire difficulty of K$''$ is the indicator $1_N$** | **proved** (second-derivative test at $y=m$, not $y=Y^{1/3}$); measured $I_1/Y^{1/4} = 0.355$ flat to $1.0\%$ over five decades, and the truth is better than the proof (flat in $m$, not $\sqrt m$) | **350** |
| **27** | **the dichotomy on $1_N$: cutting $N$ into its $P = 0.447Y^{1/3}$ passages costs $0.316\,Y^{7/12}/\sqrt m$, above trivial for $m < 0.0999Y^{1/6}$; expanding $1_N$ in Fourier reinstates the weight with $\mathrm{TV}\asymp k$. On a typical passage $\lvert f''\rvert\ell^2 = 1.21mY^{-1/6} < 1$, so the passage sum *is* a geometric series and all cancellation must come from across passages** | **derived + measured**; covers the two standard treatments of an indicator and is **not** a proof that no method does better | **350** |
| **28** | **Lemma PC: $\sum_{m\le M}\lvert T_m\rvert^2 = M\lvert N\rvert + \sum_{x\ne x'}D_M(u_x-u_{x'})$ exactly — and hence **no counting argument can prove K$''$**: by pigeonhole $\lvert N\rvert^2/M-\lvert N\rvert$ pairs lie within $1/M$, so bounding $D_M$ by $\lvert D_M\rvert$ *is* the large sieve and loses by $\lvert N\rvert(1+\ln M)/M$. Every proof of K$''$ must exhibit cancellation **inside** the kernel** | **proved** (identity verified to $1.2\cdot10^{-13}$, loss factor to $5\cdot10^{-7}$); does not rule out a proof that keeps the kernel's sign | **354** |

## The math

### 1. The faces of the obstruction

Exact counting below $Y$ has to deliver three things at once: the *size* of the sum, the *exactness*
of each floor, and a statement at *every* $Y$ rather than almost every $Y$. Each face has its own
barrier below: exactness is faces 2 and 6, size is face 3, every-$Y$ is faces 8–10. The useful lesson
of 26 December is that these are independent — the size has been available all along (§5.4), and what
is missing is exactness cheaply and pointwise control.

27 December adds a fourth face and it subsumes the first: **rounding**. Theorem SS (§6 below) shows
that the exceptional set exists only because the method rounds, that it is self-similar, and that the
recursion it generates cannot terminate. The exactness face is then the only escape, and the ladder
is the only architecture that takes it.

### 2. The degree ladder, closed

**Proposition 1 (model lower bound; proved, section 261).** Let $\mathcal M_d$ be the model on
$(z, A]$ in which the integers are partitioned into consecutive pieces, each carrying one real
polynomial $P_i$ of degree $\le d$ with $\lfloor P_i(t)\rfloor = \lfloor Y/t\rfloor$ at every integer
of the piece, at cost one unit per piece plus $z$ for direct evaluation below $z$, the primitive
$\sum_{t\in I}\lfloor P\rfloor$ being free. Then for $Y > Y_d = (C_d^{d+1}2^{d+2})^2$,

$$E + z \;\ge\; \frac{Y^{1/(d+2)}}{W_d+1},\qquad W_d = \max(2d+3,\,4C_d+1),$$

$$C_d = \left(\frac{(4(d+1))^{d+1}}{(d+1)!}\right)^{1/(d+1)} = 5.656854,\ 6.603854,\ 7.228816,\ \nearrow 4e = 10.873127 .$$

The engine is the exact divided difference of $f(t) = Y/t$, $f[t_0,\dots,t_{d+1}] =
(-1)^{d+1}Y/(t_0\cdots t_{d+1})$, verified symbolically for $d = 1,\dots,4$ and in section 261 for
$d \le 6$ in exact rationals. Boundedness of $C_d$ keeps the constant polynomial in $d$, which is
what makes the corollary bite: a method in $\mathcal M_d$ running in $\log^cY$ forces $d \gg \ln
Y/((1+c)\ln\ln Y)$. **Approximation alone cannot reach polylog; it needs the arithmetic of $Y$.**

What Proposition 1 does **not** say: it bounds a piece count, never a running time, since the
primitive is free in $\mathcal M_d$; and $\mathcal M_d$ is not the uniform integer model with floor
that point 49 asks for. It earns no point.

**Proposition 2 (the piece definition; derived and measured, sections 272, 273).** If a piece is cut
where the Taylor error first reaches $1$ then $\lfloor P(t)\rfloor \ne \lfloor
Y/(x_0+t)\rfloor$ whenever the error straddles an integer; with error $\asymp (t/\ell)^{d+1}$ the
expected mismatch fraction is $\int_0^1 u^{d+1}\mathrm du = 1/(d+2)$, measured $0.266, 0.247, 0.247,
0.249$ at $d = 2$ against $0.250$ and $0.195, 0.197$ at $d = 3$ against $0.200$ (section 272),
reproduced with a held-out $d = 4$ at ratios $0.930, 0.919$ (section 273). Such a piece carries
$\Theta(\ell)$ floor mismatches. **Every cost computed in sections 261–270 was computed for pieces
that do not reproduce the floor.** Cutting at error $<1/M$ gives $\ell = (x_0^{d+2}/(MY))^{1/(d+1)}$
and makes the two correction sets the same order.

*Added (§318 item 1(a)).* The cut rule is exactly "degree-$(d{+}1)$ remainder $1$", and at $d = 2$ it
has the clean form

$$\gamma\ell^3 = x_0, \qquad \gamma = Y/x_0^3,$$

equivalently $Y\ell^3/x_0^4 = 1$, with the integer-rounded $\ell$ inside $1\pm4/\ell$ (0 of 70 pieces
outside; 0 of 60 held out). This is the form used in §7 below.

**Proposition 3 (the output floor and the corrected table; proved, section 273 — with a 27 December
qualification).** With the piece definition of Proposition 2 the architecture pays $M$ harmonics,
$\Theta(\ell/M)$ near-integer corrections, $\Theta(\ell/M)$ floor mismatches and a location cost
$\ell^{c_L}$. Since $M + \ell/M \ge 2\sqrt\ell$ with equality at $M = \sqrt\ell$,

$$C = \max(1/2,\ c_L), \qquad T(d,C) = Y^{\frac{2-C+Cd}{2(d+2-C)}},\qquad T(d,\tfrac12) = Y^{\frac{d+3}{2(2d+3)}} .$$

| $d$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | $\infty$ |
|---|---|---|---|---|---|---|---|---|---|
| total at $C = 1/2$ | $2/5$ | $5/14$ | $1/3$ | $7/22$ | $4/13$ | $3/10$ | $5/17$ | $11/38$ | $1/4$ |
| $c^{\ast\ast}(d) = \frac{2(d-1)}{3d-1}$ | $0$ | $2/5$ | $1/2$ | $6/11$ | $4/7$ | $10/17$ | $3/5$ | $14/23$ | $2/3$ |

Beating $Y^{1/3}$ needs $C < c^{\ast\ast}(d)$. Against the floor $C \ge 1/2$: **degree $2$ is
impossible**, **degree $3$ is an exact knife-edge**, **degree $4$ is the first feasible degree**,
with slack $1/22$. An independent grid optimiser agrees with the table to $5.6\cdot10^{-17}$ at all
eight degrees. With the only *complete* locators available — the scan and the wraps, both $c_L = 1$
(Proposition 6) — the grid returns $T(d,1) = Y^{1/2}$ for every $d$: the ladder collapses to direct
evaluation of the whole band at every degree.

**The qualification, and it is this revision's most important correction (§§316, 326, 327).**
Proposition 3 justifies the floor $C \ge 1/2$ by calling the term $\ell/M$ *the size of the output*.
That is false above the balance point, and for **both** of the $\Theta(\ell/M)$ terms. The
near-integer term collapses by Theorem BR, to the signed count $\Delta$ (§7.1). The floor-mismatch
term collapses for a simpler reason: the degree-$d$ Taylor error

$$P_d(t) - Q(t) \;=\; (-1)^d\,\frac{Y\,t^{d+1}}{x_0^{d+1}(x_0+t)}, \qquad Q(t) = \frac{Y}{x_0+t},$$

has **constant sign in $t$**, so wherever it is at most $1$ in absolute value the floor difference
lies in $\{0,(-1)^d\}$ pointwise and the total mismatch correction is exactly $(-1)^{d+1}|F|$ — one
integer, no remainder, at the error-$1$ cut as well as at the error-$1/M$ cut, and at every degree
(Proposition BR2, §327: verified to $d = 6$ and unaffected at a divisor-aligned $x_0$; at the $1/M$
cut $F \subseteq S_-$ outright, $0$ exceptions in $95$ pieces). The displayed identity and the
pointwise jump set were re-derived here (`CHECKS2.md` items 2 and 5).

So the floor survives as a statement about *enumeration* — any method that resolves the points one at
a time pays $|S|$ — but **not as an information-theoretic floor, for either term**, and that
distinction is where points 49 and 50 now rest (§7). **No entry of the table moves.** One
quantifier belongs with it: at the error-$1$ cut Proposition 2 independently forces per-piece exponent
$1$, which is stronger than $1/2$, so the table's own cut is the error-$1/M$ cut and the withdrawal
costs it nothing (§327 item 3). The correction therefore runs **against** this project: the
withdrawal is wider than §316 and revision 1 claimed, not narrower.

**Proposition 4 (the domain barrier; proved, section 270).** With $A_2 = Y/x^3$ the sub-piece method
has $\ell' \le A_2^{-1/2}$, so $\ell' \ge 1 \iff x \ge Y^{1/3}$, and where it operates
$(\text{pieces})\times(\text{per-piece cost}) = x\,A_2^{1/3} = Y^{1/3}$ **identically in $d$ and in
$x$**. Hence the band total is $\asymp Y^{1/3}\log Y$ for every $d \ge 2$ and every batch strength, a
free batch included. $Y^{1/3}$ is the scale at which the second difference of $Y/x$ reaches $1$,
which is also where the degree-$1$ Farey cell reaches length $1$: the architecture is pinned by its
domain, not by its cost.

Two subsidiary facts kill the batch idea at its premise (section 270). Consecutive sub-piece slopes
do form an arithmetic progression, $\alpha_i = B + i\delta$ with $\delta = 2A\ell'$ (exact, $0$
failures on $1600$ sub-pieces), but at the optimal $M$ one has $\ell'/\delta^{-1/2} = \sqrt2$
exactly, and the realised sharing is far below the ceiling, the median number of shared leading
partial quotients being $1$. And merging $w$ sub-pieces leaves residual $A(w\ell')^2 = w^2/M$,
independent of $w$.

**Proposition 11 (the degree is capped twice, and the first cap is confirmed from outside; proved in
exact rationals, section 315).** Li's published $N^{9/28+o(1)}$ algorithm for $D(N)$
(`references/Li_2609.29949.pdf`, read verbatim) raises the degree of the **dual** phase, not of a
primal piece, and its own curvature restriction reads, in his words: *"keeping it at most $h$
requires $h \ge (R+3)/(4R+6)$, so even before paying for a moment table, $R = 3$ cannot improve on
$1/3$ by this scheme."* That requirement and Proposition 3's row at the output-size floor are **the
same rational function of the degree**:

$$\frac{R+3}{4R+6} \;=\; \frac{d+3}{2(2d+3)} \qquad (4R+6 = 2(2R+3)),$$

so the agreement at all nine tabulated entries is an identity once both closed forms are written, and
the content is that **a dual curvature constraint and our primal output-size constraint produce the
same cap** — which is what Theorem D (§303) and §310's fixed-point finding predict. His algorithm
lands exactly in the window our table predicts for a degree-4 method:

$$\tfrac{7}{22} = 0.318182 \;<\; \tfrac{9}{28} = 0.321429 \;<\; \tfrac13 .$$

**No floor of this project is contradicted by a published algorithm** — checked in exact rationals,
because a contradiction would have been the most important finding of the day.

Second cap, his own: the moment table has $K^{R(R+1)/2}$ keys, **triangular** in the degree, so
balancing table construction against block queries gives $h = T_R/(3T_R+1)$ with $T_R = R(R+1)/2$ —
$3/10, 6/19, 10/31, 15/46, 21/64, \ldots$ — **increasing back to $1/3$**. Taking the binding
constraint at each $R$, $\max\bigl((R+3)/(4R+6),\,T_R/(3T_R+1)\bigr)$ is $1/3$ at $R = 3$,
$\mathbf{10/31 = 0.322581}$ at $R = 4$ and $15/46 = 0.326087$ at $R = 5$: **$R = 4$ is the unique
integer optimum**, and his $9/28$ improves on $10/31$ only by a refinement in the fourth coordinate
that drops one power ($K^{10} \to K^9$). *In his architecture, raising the degree asymptotically
restores the very exponent it beats.* Status note: the general-$R$ table balance is §315's extension
of Li's $R = 4$ argument, validated by reproducing his $10/31$; Lemma 10's construction cost and his
Sections 3 and 6 were not read line by line.

**2.x Exact polynomial partition: a different class, and it costs more (§§338, 340, 345).** The ladder
above prices *approximate-and-round* pieces. A natural escape is to drop the approximation: partition
the range into intervals on which $\lfloor Y/x\rfloor$ agrees with a polynomial of bounded degree
**exactly**, and sum each in closed form. That is a different object from the model floor
$Y^{1/(d+2)}$, so it needs its own accounting, and it fails by a wider margin.

*The method exists and is exact.* At a degree-$2$ piece, $w(t) = \lfloor(t^2+c)/x_0\rfloor$ is
monotone, so **every wrap class is an interval**; on each the modulus is inactive, $\psi$ is polynomial
and its sum has a five-term closed form (§§335, 338; $0$ failures in $2725$ inside the regime
$\ell\le(x_0+1)/2$, which the band is $100\,\%$ inside). Its price is $Y^{1/3}$ — consecutive exponents
$0.3303, 0.3295, 0.3329, 0.3323$ over $10^8$ to $10^{16}$ — so the nearest thing to a positive result
lands **on** the barrier rather than under it. §340 then located that figure: it is the value of the
cost law at the band's **top endpoint**, extended to the band by substituting the endpoint's arithmetic
at every piece, exact at the top piece and undercounting by $7.2$ to $43.8$ away from it.

*Proposition RL (§340; proved, and §345 finds it stronger than its original phrasing).* A polynomial
matching $\lfloor Y/x\rfloor$ on a run of **consecutive** integers has integer Newton coefficients, so
$Q = \sum_j\Delta^jf(a)\binom{x-a}{j}$ is integral at every integer — not merely at the run's points.
Its top finite difference is therefore an integer, and comparing a run's ends gives
$\lvert a_d\rvert(\Lambda-d)\le2^d$: either $\Lambda\le d+2^d$, or $Q$ is linear **with integer slope**,
and an integer slope must track $-Y/x^2$, whence $\Lambda\le1+1/\lVert\gamma\rVert$.

*The count, and its constant.* The minimum number of maximal such intervals is therefore governed by
$\sum_x\lVert Y/x^2\rVert$, and measured exactly (greedy is optimal because run-admissibility is
monotone in both endpoints):

| | $10^8$ | $10^{10}$ | $10^{12}$ | $1.678\cdot10^{13}$ **held out** |
|---|---|---|---|---|
| $K_1$ | $2\,685$ | $25\,855$ | $251\,975$ | $1\,024\,411$ |
| $K_2$ | $2\,275$ | $22\,431$ | $221\,649$ | $904\,994$ |
| $K_3$ | $1\,882$ | $18\,375$ | $180\,828$ | $737\,277$ |
| $K_1/\sqrt Y$ | $0.2685$ | $0.2586$ | $0.2520$ | $0.2501$ |
| $K_1/Y^{1/3}$ | $5.78$ | $12.00$ | $25.20$ | $40.01$ |

Exponents are $0.492$–$0.499$ at every degree, so the minimum is $\Theta_d(\sqrt Y)$ at $d = 1,2,3$ and
$Y^{1/2-o(1)}$ at degree $\ln Y/\ln\ln Y$ (degree enters only through $2^d$): **a factor $Y^{1/6}$
*above* $Y^{1/3}$, not below it**, with $K_3/K_1 = 0.70, 0.71, 0.72$ **rising**, so degree buys a
constant and never an exponent. The limiting constant is not $\zeta(3/2)/8 = 0.3266$ (§340's
derivation, which sums the large-$n$ approximation and overshoots by $1.3063$) and not $1/4$: within
each unit sweep the measure is $\propto\gamma^{-3/2}$, so

$$\lim_{Y\to\infty}\frac1{\sqrt Y}\sum_{x\le A}\Bigl\lVert\frac Y{x^2}\Bigr\rVert
\;=\; \tfrac12\int_1^\infty\lVert g\rVert\,g^{-3/2}\,dg
\;=\; 4\zeta(-\tfrac12)\bigl(2^{-1/2}-2\bigr)+2-2\sqrt2 \;=\; 0.246671637\ldots,$$

matching a held-out $Y = 999\,999\,999\,989\,989$ to $8.1\cdot10^{-7}$ (§345). **Owed:** that
$K_1/\sum\lVert\gamma\rVert\to1$ is measured, from above, and not proved, so $K_1/\sqrt Y\to0.2467$
inherits that gap; the **exponent** does not depend on it.

> **Conjecture RL1** (named here, since revisions 4 and 5 both carried it unresolved).
> $K_1\big/\sum_{x\le A}\lVert Y/x^2\rVert \to 1$ as $Y\to\infty$ — equivalently, the maximal linear
> runs attain the length $1+1/\lVert\gamma\rVert$ of Proposition RL asymptotically in the mean. It is
> **not proved**, and revision 6 states it as a conjecture rather than leaving it as a gap in a
> constant.

**What revision 6 adds to it: the rate is not unknown.** A third scale, computed here
([`CHECKS6.md`](CHECKS6.md) C9), gives $K_1 = 2685,\ 25\,856,\ 251\,976$ against
$\sum\lVert\gamma\rVert = 2461.9,\ 24\,669.6,\ 246\,655.0$ at $Y = 10^8, 10^{10}, 10^{12}$, so the
ratio is $1.0906,\ 1.0481,\ \mathbf{1.0216}$ and the **excess over $1$ decays like a power**:
$0.0906, 0.0481, 0.0216$, consecutive ratios $0.531$ and $0.449$ against $100^{-1/8} = 0.5623$ and
$100^{-1/6} = 0.4642$. Two ratios pin no exponent — this paper's own repeated lesson — so no exponent
is claimed; what is claimed is that the approach to $1$ is a power rather than a logarithm or a stall,
which is more than "a limit whose rate is unknown". Since $K_1/\sqrt Y$ is measured $0.2685, 0.2586,
0.2520$ and $0.2492$ at $10^{14}$ (§345's four scales, the last two reproduced here), the figure
$0.2467$ is approached **from above** at that same power rate, consistently.

*What this does not bind.* It binds partitions into intervals carrying an exact polynomial. It does
**not** bind $\lfloor P\rfloor$-matching with $P$ not integer-valued — where this paper's own
$Y^{1/3}$ baseline lives — nor **overlapping** decompositions with cancellation between parts, nor the
analytic route of §9. Against the hull: the interval count is **not** controlled by the vertex count,
$K_1/V(Y) = 12.1, 25.0, 52.5, 83.4$, i.e. $0.52\,Y^{1/6}$ above it — valid as a lower bound and
vacuous. **The binding constraint is the arithmetic of $Y/x^2$ against the integers, not the hull's
curvature.**

### 3. Locating the near-integer points

**Proposition 5 (the gap alphabet; measured, section 272).** On one piece and one modulus the
**linear** Taylor part has $3$ distinct integer gap lengths (the three-distance theorem; $2$ at
degeneracies), the **quadratic** part has $\Theta(N)$ — ratios $0.989$–$1.000$ with growth slope
$0.9998$ over $N = 64$–$32768$. Three-distance is exactly what Euclid exploits at degree $1$. *49's
barrier in one line: the degree-$2$ near-integer set must be described in fewer than $\ell$
operations, and its gap alphabet has size $\Theta(\ell)$.*

**Proposition 6 (the square condition and the complete locator; proved and measured, sections 265,
272).** With $s = 2At+B$ and $D = B^2-4AC$, $s^2 - D \equiv 4A((At^2+Bt+C)\bmod q) \pmod{4Aq}$, an
exact integer identity ($4800$ of $4800$; re-verified on $3907$ cases in section 272). Locating the
near-integer points of a degree-$2$ piece is therefore the quadratic sieve's search. Enumerating the
quotient is a **complete** locator ($0$ misses, $0$ false positives at six scales) at cost $U = \ell
Y/x_0^2 \ge \ell$, with equality only at $x_0 = \sqrt Y$. Both complete enumerations available are
$\ge \ell$.

Three attacks on that search are excluded at their premises (section 272): lattice reduction, because
the determinant condition gives $N^2 \lesssim M$ while solutions exist only for $M \lesssim N$;
class-group arithmetic, twice over, since the condition is **linear in $u$** and a ladder piece covers
a fraction $\ell/x_0^3 \in [5\cdot10^{-17}, 5\cdot10^{-9}]$ of a period; and CRT
meet-in-the-middle, because an interval is not a product set in CRT coordinates.

One caution recorded with the data (section 272): the located set and the genuine near-divisors agree
in *count* to $3$ % but overlap in only $0.42$–$0.58$ of their elements, Jaccard falling $0.42 \to
0.27$. "The locator enumerates the near-divisors" would be a false claim. *Theorem SS (§6) now
explains the discrepancy: the two sets are shells of the same shape at different tapers.*

*Added (§318 item 1(b)).* At $d = 2$ the residue has an exact closed form. With $D = x_0^3$ and
$r_t = Y(x_0^2-x_0t+t^2)\bmod D$, the factorisation $x_0^2-x_0t+t^2 = (x_0^3+t^3)/(x_0+t)$ gives

$$(x_0+t)\,r_t \;\equiv\; Y\,t^3 \pmod{x_0^3} \quad\text{for every } t,$$

**0 failures of $44\,950$ pairs and $0$ of $71\,409$ held out** (§318), re-verified independently here
(`CHECKS.md`: 0 of 3600). It determines $r_t$ whenever $\gcd(x_0+t,x_0) = 1$, and it is why the
obstruction one level down is **cubic**: the numerator is $Yt^3$.

### 4. Class numbers: a barrier for point 50 (classical)

**Proposition 7 (classical; verified, section 265).** For $p \equiv 3 \pmod 4$, $p > 3$, and every $a$
coprime to $p$, with $S(a,p) = \sum_{t<p}\lfloor at^2/p\rfloor$,

$$h(-p) \;=\; \chi(a)\Bigl[\,S(a,p) - \frac{a(p-1)(2p-1)}{6} + \frac{p-1}{2}\,\Bigr].$$

Dirichlet's class number formula in elementary dress. Verified on $1538$ pairs with zero failures
(section 265), $h$ computed two independent ways and re-checked against PARI, and on $156$ further
pairs by h234. On the complementary class the sum degenerates exactly.

Consequence: **a polylog full-period quadratic floor sum would give polylog class numbers**. The
exponents are now corroborated rather than recalled (§313): Shanks and Hafner–McCurley give
$O(|D|^{1/4+\varepsilon})$ unconditionally and $O(|D|^{1/5+\varepsilon})$ under GRH, with
$L[1/2,\sqrt2]$ heuristic — **but the 1969/1989 papers themselves remain unread**, so the status is
"corroborated twice from secondary sources", not "cited". This is a named barrier for point **50**,
and not for point 49, because no full period fits inside a ladder piece (section 265, and Proposition
6 from the other side).

### 5. The every-$Y$ side

#### 5.1 The null is forced

**Proposition 8 (proved; sections 271, 276).** For a fragment of length $\ell$ with step $\theta$,
$B = \sum_{h<\ell}\psi(c+h\theta)$:

$$E_c[B] = 0 \text{ termwise},\qquad \int_0^1 E_c[B^2]\,\mathrm{d}\theta = \frac{\ell}{12}\quad\text{exactly, for every }\ell ,$$

since $\{d\theta\}$ is equidistributed for each fixed $d \ge 1$ while $\int_0^1 B_2 = 0$; equivalently
$E_c[B^2] = (2\pi^2)^{-1}\sum_{m\ge1}m^{-2}|\sin\pi\ell m\theta/\sin\pi m\theta|^2$, whose
$\theta$-average is $\ell\zeta(2)/(2\pi^2) = \ell/12$ ($\zeta(2)/(2\pi^2) = 1/12$ re-verified here).

**So the random-sign null measured in sections 248, 259 and 264 is an identity, not a coincidence.**
The individual fragments are strongly coherent and increasingly so — pooled $\sum B^2/\sum(\ell/12) =
1.626, 2.099, 2.582, 3.102$ over $10^8$–$10^{13}$ — while their $\theta$-average stays at the
independent-signs value. **It fixes the second moment only and says nothing about signs.**

#### 5.2 The coefficient-blind cap

**Proposition 9 (focusing; proved, section 250).** For any real frequency set of size $N$ with spread
$\Lambda$ and any window with $|W| \ge 1/\Lambda$, the coefficients $a_\theta = e(-\nu_\theta u_0)$
give $|S(u_0)| = N$ and $\mathrm{Re}\,S \ge N/2$ on $|u-u_0| \le 1/(6\Lambda)$, hence
$|W|^{-1}\int_W|S|^p \ge N^p/(2^p3\Lambda|W|)$. A mean value that uses the weights only through
$|w_\theta|$ holds only for $p \le p^{\ast} = 2\ln(\Lambda|W|)/\ln N \to 3$, and at $p = 6$ fails by
$N^3/(\Lambda|W|) = Y^{1/2}/\Lambda$. **Section 248's threshold $s \le 3/2$ and its $Y^{1/2}$
sixth-moment deficit are sharp for every coefficient-blind method.** Measured: crossover at $p =
3.318$ against $p^{\ast} = 3.474$, and section 248's near-energy excess is exactly $1/9$ of this floor
($9\times75.00 = 675.03$).

**Added — where point 48's deficit actually sits (§284).** Pointwise the matter is settled in one
line: if $B$ bounds $|\sum_\theta w_\theta e(\nu_\theta u_0)|$ for every $(w_\theta)$ with
$|w_\theta| = r_\theta$, then $B \ge \sum_\theta r_\theta$ — take $w_\theta = r_\theta e(-\nu_\theta
u_0)$. **At a single $Y$ a coefficient-blind bound *is* the triangle inequality, with constant
exactly $1$**, so no recognised hypothesis (RH, Lindelöf, exponent pairs, GLH) can give Theorem N.
And the budget localises the deficit: against the measured narrow trivial bound $\sum|B|/\mu_{\rm
block} = 0.62$–$0.64$, *perfect* square-root cancellation in $j$ buys the factor $0.64/0.45 =
\mathbf{1.42}$ and nothing else, flat to three digits across four decades. **The required saving is
entirely in the $k$-sum.**

**What point 48 now rests on, with quantifiers (§§324, 328).** The non-blind input exists and is not
computable from the index: the blind bound is stable to $3.0$ % across random $Y$ while the quantity
it bounds varies by a factor $2350$, so the coefficients carry essentially all the information, yet
none of six computable statistics of $k$ reaches $\mathrm{sign}(\Xi_k)$ or $\Xi_k$ above
$\max|z| = 2.513$ against $400$ within-$Y$ shuffles with an injection floor at an $8$ % bias, and
averaging in $Y$ buys only $1.10$ — the quantifier *every $Y$* is what makes that insufficient. What
is left is a single statement:

**Hypothesis K (§284), refuted 27 December 2026 — stated here because the refutation is ours and
the paper must carry it.** *There is $\delta > 0$ such that for every integer $Y$, every top-of-band
block and every $m \ne 0$,*

$$\Bigl|\sum_{k_1 < k \le K_0}\ \sum\nolimits^{\ast}_{j \bmod k}\ \sum_n w_{m,k}(j;n)\,e\bigl(2m\sqrt{Y(nk+j)/k}\bigr)\Bigr| \;\ll\; |m|^{-\delta}\,Y^{1/3-\delta}.$$

The reduction to Theorem N is by the $m$-weight, $\sum_{m\ne0}\frac1{2\pi|m|}|m|^{-\delta}Y^{1/3-\delta}
= \frac1\pi\zeta(1+\delta)Y^{1/3-\delta}$, finite for each fixed $\delta$ with constant $\asymp1/\delta$
($3.723$ at $\delta = 0.09$, re-derived here) — so **it is a reduction, not a standard hypothesis**, and
it degrades smoothly as $\delta\to0$.

**This hypothesis is false, and §347 refuted it by testing it.** It had become the single thing point
48 rests on without anyone asking whether it is *true* as opposed to consistent with the data: every
supporting measurement was of the $m$-summed quantity $B$, and **no run had ever varied $m$**. Two
independent failures, neither repairable in place:

1. **There is no decay in $m$.** Since $w_{m,k}(j) = \sum_{x\in I}e(-mjx/k)$ (§324), the left side
   above, with weight and phase recombined, **is** the true $m$-th harmonic
   $T_m = \sum_{x\in N}e(m\,u_x)$ — so the test is implementation-independent. Median
   $|T_m|/\sqrt{|N|}$ over $m\in[1000,2000]$ is $1.015$, $0.994$, $0.997$ at $Y = 10^9$, $10^{10}$ and
   a held-out $10^{12}$, with flatness ratios $1.025$, $1.119$, $0.990$: the harmonics sit **on** the
   random-phase floor $\sqrt{|N|}\asymp Y^{1/4}$ and are **flat in $m$** out to $m = 2000$, the
   maximum growing logarithmically ($1.318$ from $M=100$ to $M=2000$ against Rayleigh's
   $\sqrt{\ln2000/\ln100} = 1.2847$, $2.6$ %), so $\sup_{m\le M}|T_m| \asymp \sqrt{|N|\ln M}$. Since
   $|m|^{-\delta}Y^{1/3-\delta}\to0$ while $|T_m|$ does not, **K fails for every fixed $\delta$** once
   $|m| > Y^{(1/12-\delta)/\delta}$ — and at the $\delta = 1/12$ that the reduction wants, already at
   $m = O(1)$.
2. **K's weight stops representing the object before the regime K quantifies over.** Comparing each
   narrow passage's true $|\sum_{x\in I}e(mu_x)|$ with the geometric-sum model that *defines* the left
   side, the aggregate ratio is $1.044, 1.058, 1.059$ at $m = 1,2,3$ and then collapses to
   $0.779, 0.524, 0.516, 0.586$ at $m = 4,5,7,8$, worst per-passage error rising from $4.1$ to
   $624$–$915$ against passage lengths $\approx100$. Writing $m^{\ast}$ for the largest $m$ at which the
   model holds to $15$ % in aggregate, $m^{\ast} = 2,2,3,4$ at $Y = 10^8,10^9,10^{10},10^{12}$. **So K
   is not merely false; outside $|m|\le m^{\ast}$ it is not a statement about the narrow-passage sum at
   all.** This also kills the $k\mid m$ spike one would predict from the algebra ($k\mid mj$ iff
   $k\mid m$, whereupon $w = |I|$ with no cancellation): measured, such $m$ are consistently
   *smaller*, $S/G = 0.791, 0.776, 0.807$, because $w$ ceases to track the truth before any $k \mid m$
   matters. And the low harmonics are suppressed on **exactly** that range — $|T_1|$ has median
   $0.0149\sqrt{|N|}$, a factor $67$ *below* the floor, and the range where $|T_m| < 0.2\sqrt{|N|}$
   equals $m^{\ast}$ at $6$ of $6$ $Y$: the suppression *is* the Dirichlet-kernel cancellation, and
   beyond it the model breaks and the sum goes to noise. One mechanism, two faces.

Neither quantifier is at fault: a perfect square, a square plus one and a highly composite $Y$ all give
$0.631$–$0.779$ of the random-$Y$ median with floors $0.977$–$1.095$ — *below* random, not above — so
§344's $\beta\to1$ at the band top does **not** propagate to the harmonics. (§328's own control point
$10^{10} = (10^5)^2$ is itself a perfect square.)

**5.1d The repair, and what point 48 actually rests on now (§§347, 350, 351, 353).** The data force a
weaker statement in form and a stronger one in content. §347 states it as *"there is
$\varepsilon \ge 0$ with $|T_m| \ll Y^{1/4+\varepsilon}$ uniformly"*; **that existential form does not
imply Theorem N, and the correction is revision 5's** (see 3 below). The form the pointwise chain
needs is:

> **Hypothesis K$'$.** For **every** $\varepsilon > 0$, $\;|T_m| \ll_{\varepsilon} Y^{1/4+\varepsilon}$,
> uniformly in $Y$, in the block and in $m$, where $T_m = \sum_{x \in N}e(m u_x)$ is the **true**
> $m$-th harmonic of the narrow-passage sum. Equivalently $\sup_m |T_m| = Y^{1/4+o(1)}$.

**0. What refutes K, precisely — and what does not (§353, new here).** An independent replication
rebuilt §347's harmonics from passlib's per-$x$ definitions by direct exponentials rather than its
trig or complex recurrence, matched the four published machinery figures exactly (npass $961$, narrow
$956$, narrow net $-17.41970046697554$ to every digit, narrow $\sum|B| = 636.5297847669748$), and
**reproduced every measured figure** at three fresh random $Y$ per scale plus a held-out
$Y = 100\,783\,096\,444$. It also **withdrew the argument for §347's first clause.** That clause
writes $w_{m,k}(j) = \sum_{x\in I}e(-mjx/k)$ and concludes that K's left side *is* $T_m$, hence that
testing $T_m$ is implementation-independent; but the identification needs $u_x$ to be **linear in $x$
on a passage**, and it is not — passlib builds $u$ from $\gamma = Y/x^3$ and $\beta = \{Y/x^2\}$, both
varying across the passage. The aggregate ratio of true to model passage sums is

| $m$ | $1$ | $2$ | $3$ | $4$ | $5$ | $6$ | $7$ | $8$ | $20$ | $50$ | $100$ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| $Y = 10^{10}$ | $0.998$ | $1.001$ | $1.004$ | $0.732$ | $0.477$ | $0.812$ | $0.489$ | $0.499$ | $0.323$ | $0.388$ | $0.382$ |
| random $10^{10}$ | $0.999$ | $0.994$ | $0.998$ | $0.731$ | $0.486$ | $0.811$ | $0.484$ | $0.503$ | $0.322$ | $0.389$ | $0.378$ |
| held out | $0.997$ | $0.997$ | $0.996$ | $0.738$ | $0.483$ | $0.809$ | $0.476$ | $0.508$ | — | — | — |

— three independent $Y$ agreeing to $0.01$, reproducing §347's own `mech.py` by a second
implementation. **So K's left side is $T_m$ only for $m \le 3$, and §347's item 2, which measures
flatness over $m \le 2000$, operates entirely outside the range where the two objects agree: it
cannot establish that K's literal $|m|^{-\delta}$ is false.** What does refute K is §347's **item 3**,
the weight's collapse at $m^{\ast} = 2$–$4$, and that suffices alone. This is the seventh limits axis
in its purest form — *§347 proves in item 3 what it relies on the contrary of in item 1* — and the
paper states the refutation on item 3 only.

Two further findings of §353 belong here. (i) **K's phase $2\sqrt{YL}$ is correct**: fitting
$u_x \equiv C - (j/k)x \pmod 1$ per passage, the implied intercept has within-passage sd $0.0088$ and
$C$ sits at circular distance $0.0176$ from $2\sqrt{YL} \bmod 1$, against $0.2434$ from $\sqrt{YL}$
and $0.2543$ from a random phase. But a phase good to $0.0176$ turns is randomised once
$m \cdot 0.0176 \gtrsim 0.1$, i.e. at $m \gtrsim 5.7$ — **the same threshold as the weight's
collapse**, with $M_{\rm supp} = M_{\rm valid} = 3$ at $3$ of $3$ $Y$. §347 called the suppression and
$m^{\ast}$ "one mechanism, two faces"; there are three, the third being that K's phase stops
*locating* the passage at the same $m$ at which its weight stops *sizing* it. (ii) **§349's grid
condition does not reach the harmonics**: at $10^{10}$, a perfect square with $c = 0$, the medians,
flatness and $|T_1|$ suppression are indistinguishable from three random $Y$ with $c/X = 0.61, 1.19,
1.60$ — so the factor-$\approx2$ inflation §349 found in first-piece statistics does not touch $T_m$
(§5.3 below).

Four things about K$'$ itself, the last two new here:

1. **It is about the object, not about a model of it.** $T_m$ is defined without the geometric-sum
   weight, so failure mode 2 above cannot recur: there is no representation to outlive its range.
   §353's item 0 is the sharpest reason to insist on this form: the *model's* validity range is
   $m \le 3$, where the object's is unrestricted.
2. **It is square-root cancellation in $x$, not decay in $m$.** $|N| \asymp \sqrt Y$, so
   $\sqrt{|N|} \asymp Y^{1/4}$ and K$'$ says exactly that the harmonics do not beat the random-phase
   floor by more than $Y^{o(1)}$ — which is where every measurement sits, **to within a constant that
   is not $1$**: §353 shows §347's "exactly on the floor" compares a measured *median* with the null's
   *rms*. For a complex Gaussian $T_m$, $|T_m|$ is Rayleigh with median $\sqrt{\ln 2}\,\sqrt{|N|} =
   0.83255\sqrt{|N|}$ (its control reproduces this as $0.8315$) and rms $\sqrt{|N|}$; the measured
   medians are $0.976$–$1.028$, i.e. $1.12$–$1.29$ (mean $1.20$) **above the null median**, and the
   measured second moment is $1.368, 1.496, 1.420$. The excess is real and lives inside $Y^{\varepsilon}$,
   so it threatens nothing — but it is the constant of §5.1e's K$''$, and *"exactly on the floor"*
   should not be repeated. §328's reduction constant
   $\asymp 1/\delta$ disappears with $\delta$; K$'$ is a standard-shaped hypothesis where K was a
   reduction.
3. **The chain closes, and only because $\varepsilon$ is quantified universally.** Theorem N needs
   $\sum_{m \le M}|T_m|/(\pi m) = o(Y^{1/3})$. Bounding each $|T_m|$ by $Y^{1/4+\varepsilon}$ and
   summing $1/(\pi m)$ gives $\pi^{-1}Y^{1/4+\varepsilon}\ln M\,(1+o(1))$, so **only uniform
   boundedness is used, never decay** — the $m$-sum contributes a logarithm, not a convergent series,
   and $M$ polynomial in $Y$ makes $\ln M \asymp \ln Y$. But
   $$Y^{1/4+\varepsilon}\ln Y = o\bigl(Y^{1/3}\bigr) \iff \varepsilon < \tfrac13-\tfrac14 = \tfrac1{12},$$
   so a single $\varepsilon \ge 1/12$ — which *"there is $\varepsilon \ge 0$"* permits — leaves the
   conclusion false while the hypothesis holds. Under the universal form the margin is
   $Y^{1/12}/\ln Y$, i.e. **$Y^{1/12}$ to spare up to a logarithm**, matching the $\delta = 1/12$ that
   square-root cancellation in $k$ gave the old reduction. Verified in exact rationals,
   [`CHECKS5.md`](../h306/CHECKS5.md) C1, re-verified [`CHECKS6.md`](CHECKS6.md) C2.
4. **The data support it at the maximum, not only at the median (§353, new here).**
   $\sup_{m\le M}|T_m|/\sqrt{|N|\ln M}$ is $1.19$–$1.33$ across **nine** $Y$ spanning $10^9$ to
   $10^{11}$, with no trend — so the universally quantified form is what the data carry, and the
   margin $Y^{1/12}/\ln Y$ is not threatened by the $20\%$ floor correction of item 2. This matters
   because a replication confirming the median alone would have left point 48 resting on less than
   this paper claims.

Measured end to end rather than at an intermediate: $W = \sum_{m\le2000}|T_m|/(\pi m)$ has
$W/Y^{1/3} = 0.3188, 0.2513, 0.1671$ at $10^9, 10^{10}, 10^{12}$, and $W \asymp Y^{1/4}$ forces
$W/Y^{1/3} \asymp Y^{-1/12}$: predicted step ratios $10^{-1/12} = 0.82540$ and $100^{-1/12} = 0.68129$
against measured $0.78827$ and $0.66494$ — **$-4.5$ % and $-2.4$ %, both steps, not one**
([`CHECKS5.md`](../h306/CHECKS5.md) C3; §347 quotes only the second). §353's independent run extends
the law to **three** scales, consecutive ratios $0.779$ and $0.833$ against $10^{-1/12} = 0.82540$
($-5.6\%$ then $+0.9\%$), and reproduces §347's own $W$ figures to $1\%$ and $0.3\%$. The harmonic expansion is validated
against the object by an independent complex-recurrence route: $\sum_{x\in N}\psi(u_x)$ reproduces
`passlib.py`'s narrow net to $7.1\cdot10^{-15}$ and the expansion converges on it to $-0.86$ % at
$M = 6\cdot10^4$.

**Nothing here proves K$'$**, and §347's own owed item stands: $|T_1|$ runs $0.95$–$12.01$ over nine
$Y$, a factor $6.4$ within one scale, so whether $|T_1|$ is $O(1)$ or a fixed small fraction of the
floor is not settled, and the factor $67$ is a median, not a law. The cheapest decisive test is to push
$m$ past $|N|$ itself — to $m \asymp Y^{3/4}$, where the $e(mu_x)$ can no longer be treated as
independent across $x$ — and ask whether $\max_m|T_m|/\sqrt{|N|}$ keeps tracking $\sqrt{\ln M}$ or turns
into a power; subsampled, that is minutes at $10^{10}$.

**5. But the proof does not consume K$'$ (§350, new here).** $W = \sum_m |T_m|/(\pi m)$ is spread
**uniformly across dyadic octaves**: at $10^{10}$ the shares are $0.26\%$ ($m=1$), $0.67\%$, $6.70\%$,
$10.75\%$, $8.52\%$, $10.12\%$, $14.67\%$, $11.39\%$, $12.18\%$, $12.70\%$, $12.06\%$ (summing to
$100.02\%$, [`CHECKS6.md`](CHECKS6.md) C7), and the same flat profile holds at $10^8$ and $10^9$. No
single $m$ dominates and the small-$m$ end carries *less* than its share. So Cauchy–Schwarz on each
octave suffices, and what it consumes is a mean square:

> **Hypothesis K$''$ (§350, with §355's quantifier fixed).** $\sum_{m \sim M}|T_m|^2 \ll
> M\,|N|\,Y^{\varepsilon}$ for every dyadic $M \le M_0$, uniformly in $Y$ and in the block, where
> **$M_0$ is the cutoff of Theorem N's harmonic expansion** and $\varepsilon$ is quantified
> universally with $\varepsilon < 1/6$.

**§355 fixed two quantifiers in this statement, and the paper states the repaired form.** §350 leaves
**$M_0$ undefined**, and the bound is false for large enough $M$ — see the sweep below — so without a
cutoff K$''$ is not a hypothesis that implies anything. As §355 observes, *three nights running a
hypothesis of this project has carried a quantifier that does not carry its conclusion*: K over $m$
(§347), K$'$ over $\varepsilon$ (§351), now $M_0$. It is fixed here to the expansion's own cutoff.
§350 also states K$''$ per octave while measuring the **cumulative** $\sum_{m\le M}$, which dilutes
any single octave by (octave length)$/M$; §355 confirms no octave inside $m\le2000$ exceeds $1.9$, so
nothing was hidden — **but that was luck rather than design, and the per-octave measurement is §355's,
not §350's.**

**This is now the paper's load-bearing analytic conjecture.** The implication chain, each arrow
checked in exact rationals in [`CHECKS6.md`](CHECKS6.md):

$$\textbf{K}' \;\Longrightarrow\; \textbf{K}'' \;\Longrightarrow\; \textbf{Theorem N} \;\Longrightarrow\; \textbf{point 48}.$$

- **K$'\Rightarrow$K$''$** (C1). Bounding $M$ terms each by $Y^{1/4+\varepsilon}$ gives
  $\sum_{m\sim M}|T_m|^2 \ll M\,Y^{1/2+2\varepsilon} \asymp M|N|Y^{2\varepsilon}$, so K$'$ with
  exponent $\varepsilon$ yields K$''$ with exponent $2\varepsilon$. K$''$ is **strictly** weaker: it
  permits individual $m$ to exceed the floor by $\sqrt M$, where §353 measures the true excess as
  $\sqrt{\ln M}$ with constant $1.19$–$1.33$.
- **K$''\Rightarrow$Theorem N** (C3). On an octave, Cauchy–Schwarz gives
  $\sum_{m\sim M}|T_m|/(\pi m) \le (\pi M)^{-1}\sqrt{M\sum_{m\sim M}|T_m|^2} \ll
  \pi^{-1}\sqrt{|N|Y^{\varepsilon}} \asymp Y^{1/4+\varepsilon/2}$, and summing over
  $\asymp\log Y$ octaves gives $Y^{1/4+\varepsilon/2}\log Y$. **New here and not stated in §350: the
  $Y^{\varepsilon}$ in K$''$ is not free either.** It is $o(Y^{1/3})$ **iff**
  $$\tfrac14 + \tfrac{\varepsilon}{2} < \tfrac13 \iff \varepsilon < \tfrac16,$$
  so K$''$ tolerates exactly **twice** the exponent K$'$ does ($1/6$ against $1/12$), because the
  exponent enters through a square root. A K$''$ stated with an unquantified $Y^{\varepsilon}$ has the
  same defect revision 5 corrected in §347's K$'$ — a quantifier wide enough to admit a case the
  conclusion cannot survive — and the paper states it with $\varepsilon$ universal.

**Measured true — and the constant is a genuine excess, not a restatement (§355 corrects §350, and
corrected this revision's own first draft).** $\sum_{m\le M}|T_m|^2/(M|N|) = 1.417, 1.360, 1.404$ at
$M = 2000$ and $1.221$ at the held-out $10^{12}$ ($M = 600$); §355 reproduces those **to every digit**
by a third implementation. The right null, however, is $1$ and not $1.4427$. Expanding the square,
$$\sum_{m\le M}|T_m|^2 \;=\; M|N| \;+\; \sum_{x\ne x'}D_M(u_x-u_{x'}),$$
so **the diagonal alone gives exactly $M|N|$** and $R := \sum_m|T_m|^2/(M|N|)$ has null expectation
$1$. The measured $1.4$ is therefore a **$+40\%$ off-diagonal contribution**. §350's derivation of
$1/\ln 2 = 1.4427$ — the mean square of a Rayleigh variable whose *median* sits at $\sqrt{|N|}$ — is
**true, and is the same statement as §353's "the median is $1.20\times$ the Rayleigh median", but it
is a restatement of the measurement and not a mechanism**: a genuinely random set has off-diagonal
zero and $R = 1$ *exactly*, while a clustered set would give $|N|/M \approx 50$ at $Y = 10^{10}$,
$M = 2000$. The $+40\%$ sits between $0$ and $50$ — strong cancellation with a real residual. Revision
6's first draft repeated §350's framing and called the constant "a prediction, not an excess"; that is
withdrawn here.

**Its mechanism, located (§354).** §355 left this open and §354, concurrently, found it. By the
pair identity below, $R = 1 + {}$off-diagonal exactly, and the off-diagonal is **carried entirely by
cross-passage pairs at separation $d^{\ast} \asymp Y^{1/6}$** — the Farey-cell scale — with
$d^{\ast}/\ell = 0.699, 0.751, 0.741, 0.761$ (i.e. $0.74\pm0.03$) at four scales and a cross-passage
share of $0.990, 1.157, 1.018, 1.177$. **Same-passage pairs contribute between $-0.03$ and $+0.01$ of
it**, so the excess is not an artefact of passage interiors. Three candidate mechanisms are refuted in
the same place: short-range structure in $m$ (§353's $\rho_m(1) = -0.0056$ reconstructs $0.988$),
divisibility (§355 item 3, whose own refutation hypothesis died by a measurement that reversed its
sign), and the long passages. **What remains unexplained is why $d^{\ast}$ sits at $0.74\,\ell$**, not
that the excess exists or where it lives.

**The one regime that had never been entered, and it behaves as the algebra demands.** Every
measurement in the project had $M \ll |N|$, since $|N| = 10^4$–$10^6$ while $M \le 2000$. §355 swept
past it, and the per-octave mean $R_{\rm oct}$ **falls from $1.4$ to $1$ once $M \gtrsim 2|N|$**:

| $M/\lvert N\rvert$ | $\ll1$ | $\approx1$ | $\ge2$ |
|---|---|---|---|
| $Y = 10^{8}$ | $1.33$–$1.78$ | $0.83$ | $0.82,\ 1.15,\ 0.94$ |
| $Y = 10^{10}$ | $1.22$–$1.89$ | $1.19$ | $0.87,\ 0.78,\ 0.97$ |
| held out $1.5186\cdot10^{11}$ | $1.03$–$1.79$ | $0.98$ | $0.86,\ 0.74,\ 0.99,\ 0.89$ |

This is exactly what the diagonal expansion requires once the resolution $1/M$ passes the mean spacing
of $\{u_x\}$, so it **confirms the null rather than threatening K$''$** — and it is also why $M_0$
must be stated: the hypothesis is about the regime below this crossover. **K$''$ survived every attack
§355 mounted**, including its own registered refutation hypothesis.

Two further caveats stand: the held-out $R$ used $M = 600$ where the open scales used $M = 2000$, so
those two are not strictly comparable (§350's own item); and **K$''$ is verified only for
$M \le 2000 \lll M_0$** — now with §355's octave sweep as the single probe above it.

**On K$'$, the pricing of §5.1a below is unchanged in its arithmetic and changed in its target:**
every exponent pair still applies and still falls short *on $N$*, but what they fall short of is now
$Y^{1/4+o(1)}$ rather than $|m|^{-\delta}Y^{1/3-\delta}$ — and **§5.1e splits that verdict**, because on
the full **interval** the same machinery *succeeds*, provably. The old reduction was
**consistent with the data, and every known tool applies to it and falls short** (§§284, 343 — revision 3 said "reachable by nothing known", following §328 item 4, whose headline has since been struck as a regression on a correction §284 had already made; see §5.1a). Since $|\Xi_k| \approx c_2k$,
the trivial bound across $k$ is $S_1 \asymp Y^{1/3}$ and the square-root value is $S_2 \asymp Y^{1/4}$,
so square-root cancellation in $k$ alone gives $\delta = 1/12$ — **enough**. Measured, $T/S_2$ has
median $0.36, 1.13, 0.56$ at $10^9, 10^{10}, 10^{12}$ (the last held out) against a trivial $\sqrt{n_k}$
of $7.9, 9.5, 14.4$, with $0$ of $40$ $Y$ above $3$; fitted over the three scales $S_2 \asymp
Y^{0.2137}$ and $S_1 \asymp Y^{0.3065}$, a **measured saving of $Y^{0.093}$ where $Y^{1/12} =
Y^{0.0833}$ suffices**. But with the phase correctly normalised, $f(k) = 2\sqrt{Y(nk+j)/k}$ has
$|f''| \asymp 1.5\sqrt Y/k^2 \asymp Y^{1/6}$ — **not** the $Y^{1/3}$ of §284, which is the figure for
$k\,f(k)$ — so over a $k$-range of length $K_0 \asymp Y^{1/6}$ van der Corput's second-derivative test
returns $K_0\lambda^{1/2}+\lambda^{-1/2} \asymp Y^{1/4}$, **worse than the trivial $Y^{1/6}$ by
$Y^{1/12}$** (re-derived, `CHECKS2.md` items 8 and 9), and the higher derivatives follow the smooth
model exactly ($|f^{(3)}|k/|f^{(2)}| = 2.5$, $|f^{(4)}|k/|f^{(3)}| = 3.5$ at every scale).
**But van der Corput's second-derivative test is not what is known**, and revision 3 drew the wrong
inference from this paragraph: see §5.1a, where every exponent pair since $1920$ is priced and the
obstruction is relocated to the weight. **Hypothesis K is a conjecture, not a route.** One
clause failed and is reported: a sign-shuffle control preserving $|\Xi_k|$ puts the truth at the
$4.5$th percentile at $10^9$ and the $99.25$th at $10^{10}$ — there is residual $(k,j)$ structure
beyond independence, with no consistent direction, and no claim is made from it. **That residual is
no longer unexplained**: by Proposition R (§5.1b) the $x$-adjacent part of it is an exact
Bernoulli law with no arithmetic content, and §342 reproduces lags $1$ to $10$ from no free parameter.

**5.1a Every exponent pair applies, and every one falls short; the obstruction is the weight (§343).**
Revision 3 recorded Hypothesis K as unreachable by anything known. That was wrong, and the error was
internal: §284 already carried a paragraph headed *Correction to Section 4.4, third bullet (exponent
pairs)* concluding **"Exponent pairs are not inapplicable; they apply"**, and §328 item 4 restated the
error §284 had fixed. Three things replace it, all measured.

*(i) The admissibility hypothesis is satisfied* — stated here as a positive fact, having previously
been an open worry. With $f(k) = 2m\sqrt{Y(nk+j)/k} = 2m\sqrt{Yn}\,(1+j/(nk))^{1/2}$,

$$f^{(r)}(k) \;\sim\; (-1)^r\,r!\;\frac{m\,j\sqrt{Y/n}}{k^{r+1}},$$

the constants $-1, 2, -6, 24$ confirmed symbolically, so on a dyadic block $k\sim K$ one has
$f^{(r)}\asymp F/k^r$ with $F$ constant on the block. Measured: $0$ of $108$ blocks violate the
factor-$4$ falsifier, including at $j\asymp k$ where the expansion parameter is not small, and $0$ of
$36$ at the held-out $Y = 10^{14}$. **§328's measured derivative law *is* the admissibility
hypothesis, not an obstruction to it.**

*(ii) The criterion, and the arithmetic of every known pair.* A pair bounds $\sum_{m\sim M}e(f(m))
\ll (F/M)^pM^q$ when $f^{(r)}\asymp F/M^r$. Here $M = K_0\asymp Y^{1/6}$ and $F\asymp\sqrt Y$, so
$y = F/M\asymp Y^{1/3}$ and the bound is $Y^{(2p+q)/6}$ against the trivial $Y^{1/6}$: **a pair helps
iff $2p+q<1$, and then gives Hypothesis K with $\delta = (1-(2p+q))/6$.** The convention is forced,
not chosen — $(1/2,1/2)$ reproduces §328's second-derivative figure $Y^{1/4}$ exactly, where the rival
normalisation $F^pM^q$ reproduces nothing.

| pair | origin | $2p+q$ | bound | $\delta$ |
|---|---|---|---|---|
| $(0,1)$ | trivial | $1$ | $Y^{1/6}$ | — |
| $(1/6,2/3)$ | Weyl | $1$ | $Y^{1/6}$ | — |
| $(1/2,1/2)$ | 2nd-derivative test | $3/2$ | $Y^{1/4}$ | **worse than trivial** |
| $(9/56,37/56)$ | **Bombieri–Iwaniec** | $55/56$ | $Y^{55/336}$ | $1/336$ |
| $(32/205,269/410)$ | Huxley | $397/410$ | $Y^{397/2460}$ | $13/2460$ |
| $(13/84,55/84)$ | Bourgain | $27/28$ | $Y^{9/56}$ | $1/168$ |
| $(1/14,11/14)$ | $AAB$, classical | $13/14$ | $Y^{13/84}$ | $1/84$ |
| $(\varepsilon,\tfrac12+\varepsilon)$ | conjecture | $\to1/2$ | $Y^{1/12}$ | $1/12$ |

So **Bombieri–Iwaniec applies and is strictly worse for our sum than a classical van der Corput pair**,
as are Huxley and Bourgain: the modern apparatus loses to $AAB$ by a factor $4$ in $\delta$, because
our sum sits at $y = M^2$, far outside the $y\asymp M$ regime BI was built for, and BI buys its gain
in $p$, which the criterion charges twice. The best classical $\delta$ is itself not $1/84$: the
$A/B$ closure of the trivial pair, to depth $14$ in exact rationals, has $\min(2p+q)$ falling
$13/14\to37/40\to86/93\to110/119\to672/727\to1515/1639 = 0.924344$, giving $\delta\approx0.012609$.
The second spacing problem does not enter: the best unconditional route here is Weyl differencing plus
the second-derivative test, which uses no spacing hypothesis at all.

*(iii) What kills it is the weight.* §284 names this and asserts it; it is now measured at four
scales. For $w(k) = \sum_{x\le\ell(k)}e(-mjx/k)$ with $\ell(k) = 0.88Y^{1/3}/k$, the total variation
across the $k$-block is only $\asymp\ln K_0$ against $\max\lvert w\rvert$ (ratio flat at $0.855,
0.832, 0.871$), which is ordinary Dirichlet-kernel behaviour and is why this looks survivable. Against
the **typical** value it is a power: $\mathrm{TV}/\mathrm{mean}\lvert w\rvert = 18.78, 36.52, 79.47$
and $166.28$ at the held-out $10^{14}$, fitted exponents in $K_0$ of $0.926$ and $1.046$ over
$10^8$–$10^{12}$ and $0.960$ and $1.228$ into $10^{14}$. **$\mathrm{TV}\asymp K\cdot\mathrm{mean}
\lvert w\rvert$: Abel costs a factor $k$, and no $\delta$ of order $0.01$ survives it.** §284's one
escape — splitting at the humps — closes quantitatively: interior local maxima of $\lvert w\rvert$
number $2, 6, 13, 34$, i.e. $0.083, 0.113, 0.114, 0.138$ of $K_0$ and **rising**, so the length per
smooth piece is $6.00, 4.50, 4.38, 3.62$ and **falling**, and at length $O(1)$ no pair acts.

The four savings are correctly ordered, which checks the convention, the criterion and §328's
measurement at once: measured $Y^{0.0928}$ > conjectural $1/12 = 0.0833$ > best classical $0.0126$ >
BI $0.00298$. **The target is a weighted sum, and every tool is for unweighted ones.**

**5.1e The interval is a theorem; the whole difficulty is the indicator $1_N$ (§350, new here).**
This is the sharpest localisation the paper contains, and it reverses §5.1a's verdict on one side.

**(i) Dropping the narrow restriction, the bound is provable.** Let
$I_m = \lvert\sum_{X<x\le2X}e(mY/x)\rvert$ with $X = \lfloor\sqrt Y\rfloor$ (phase taken as
$m(Y\bmod x)/x$, so exact in integers):

| | $10^8$ | $10^9$ | $10^{10}$ | $10^{12}$ **held out** | $10^{14}$ |
|---|---|---|---|---|---|
| $I_1/Y^{1/4}$ | $0.35768$ | $0.35564$ | $0.35485$ | $0.35396$ | $0.35368$ |
| fitted exponent of $I_m$ in $m$, $m\le64$ | $0.0917$ | $0.0976$ | $-0.0372$ | $0.0363$ | — |

$I_m = 0.355\,Y^{1/4}$, stable to $1.0\%$ over **five** decades and **flat in $m$** (the $10^{14}$
column is an independent check made for this revision; the first four are §350's). And it is proved,
not merely measured: for $f(x) = mY/x$ on $x\asymp\sqrt Y$ we have $\lvert f''\rvert\asymp mY^{-1/2}$,
so the second-derivative test gives
$$\lvert f''\rvert^{1/2}X + \lvert f''\rvert^{-1/2} \;\ll\; \bigl(\sqrt m + 1/\sqrt m\bigr)\,Y^{1/4}$$
([`CHECKS6.md`](CHECKS6.md) C4, both terms in closed form). **So K$'$ — hence K$''$ — restricted to the
interval is a theorem for $m = Y^{o(1)}$**, by van der Corput alone. Two consequences. *First*, the
reason §5.1a's pairs fail and this succeeds is **a change of parameter, not of method**: for $T_m$ the
first-derivative size is $y = m$, where §343's was $Y^{1/3}$, so the pair $(1/2,1/2)$ — "worse than
trivial" in §5.1a's own table — is the right tool at $y = m$. *Second*, **the truth is better than the
proof**: flat in $m$, not $\sqrt m$. The restriction $m = Y^{o(1)}$ is necessary as stated, since
$(\sqrt m + 1/\sqrt m)Y^{1/4} \le Y^{1/4+\varepsilon}$ requires $m \le Y^{2\varepsilon}$.

**(ii) The exact step that fails is a dichotomy on the indicator.** $1_N$ is a $0/1$ weight with $2P$
jumps, where $N$ is a union of $P$ narrow passages — $P/Y^{1/3} = 0.4481, 0.4420, 0.4437, 0.4472$ over
four decades, so $P = 0.447\,Y^{1/3}$ to $1.4\%$, against the derived
$\sum_{k\le K_0}\varphi(k)\sim(3/\pi^2)K_0^2 = 0.398\,Y^{1/3}$ — of mean length
$\ell = 2.06\,Y^{1/6}$. There are two ways to handle such a weight; both are priced and both fail.

> **(a) Cut $N$ into its passages.** Each contributes
> $\lvert f''\rvert^{1/2}\ell + \lvert f''\rvert^{-1/2} = 2.913\sqrt m\,Y^{-1/12} + 0.707\,Y^{1/4}/\sqrt m$,
> and summing over the $P$ passages gives
> $$\lvert T_m\rvert \;\ll\; 1.302\sqrt m\,Y^{1/4} \;+\; 0.316\,\frac{Y^{7/12}}{\sqrt m}.$$
> The endpoint term dominates for $m < 0.243\,Y^{1/3}$. It **exceeds the trivial
> $\lvert N\rvert\asymp Y^{1/2}$ for all $m < 0.0999\,Y^{1/6}$**, and reaches $Y^{1/4}$ only for
> $m \ge 0.0999\,Y^{2/3}$ ([`CHECKS6.md`](CHECKS6.md) C5, all four thresholds in exact rationals).
>
> **(b) Expand the indicator in Fourier.** This reinstates $w_{m,k}(j)$ and with it §5.1a's measured
> obstruction: $\mathrm{TV}\asymp k\cdot\mathrm{mean}\lvert w\rvert$ at four scales, so Abel costs a
> factor $k$.

Horn (a) is the cost of $P\asymp Y^{1/3}$ boundaries; horn (b) is the cost of their Fourier dual.
**They are one obstruction seen twice**, and this makes the relation between K and K$'$ exact rather
than rhetorical: for $m\le m^{\ast}$ the passage sums *are* Dirichlet kernels (item iii), so K$'$
reduces to K's weighted sum and dies by §5.1a; for $m>m^{\ast}$ the kernels fail and K$'$ is a
genuinely different sum, but horn (a) binds it instead. Since the octave profile of §5.1d puts
$92$–$99\%$ of the weight at $m>m^{\ast}$, **most of K$'$ is not K — it is the other horn.**

**This dichotomy covers the two standard treatments of an indicator weight. It is not a proof that no
method can do better, and must not be quoted as one** (§350's own caveat, carried verbatim).

**(iii) Why horn (a) cannot be improved: there is no curvature to exploit on a typical passage.** This
is a derivation, not a fit. On a passage with $(k,n,j)$ fixed,
$$u_x \;=\; \{Y/x\} - 1 + \frac{k^2Y}{x^3} \pm\Bigl(\frac{kY}{x^2} - kn - j\Bigr)$$
is a Laurent polynomial in $1/x$ whose leading term is $Y/x$, the other two contributing
$O(k\gamma) = O(Y^{-1/3})$. So for $f = mu_x$ on a passage, $f''\sim2mY/x^3\asymp2mY^{-1/2}$, and the
total second-order phase variation across a passage is
$$\lvert f''\rvert\ell^2 \;=\; 1.21\,m\,Y^{-1/6} \qquad (\text{median; } 1.204,\,1.244,\,1.178,\,1.204 \text{ over four decades, } 3\%),$$
**below $1$ for every $m \ll 0.85\,Y^{1/6}$.** On the typical passage the phase is therefore linear to
$o(1)$ and the passage sum **is** a geometric series — which is §324's Dirichlet kernel, here *derived
from the curvature* rather than observed. **All cancellation must come from across passages, which is
exactly where K lived.** The median/maximum split also answers §347's open question about $m^{\ast}$:
the fraction of passages with $\lvert f''\rvert\ell^2>1$ at $m=1$ is $6.25\%, 4.30\%, 3.03\%, 1.50\%$
— about $1.3\,Y^{-1/6}$, so $\asymp Y^{1/6}$ passages in absolute number — but they are the **long**
ones, carrying $28.7\%, 22.2\%, 17.8\%, 13.1\%$ of the $x$'s, with the worst at
$\lvert f''\rvert\ell^2\approx8$–$13$ already at $m=1$. An aggregate test is dominated by those,
**which is why $m^{\ast}$ is $2$–$4$ and not $Y^{1/6}$**, and the $50\%$ crossover lands where the
derivation puts it ($33.2\%$ at $m=16$, $58.8\%$ at $m=64$, against $Y^{1/6}=46.4$ at $10^{10}$).

**(iv) The large sieve does not reach K$''$, and half the verdict needs no measurement.** The dual form
of Montgomery's inequality gives $\sum_{m\le M}\lvert T_m\rvert^2 \le (M+\delta^{-1})\lvert N\rvert$
with $\delta$ the minimum gap of $\{u_x\}$ mod $1$, which is $\ll M\lvert N\rvert$ only for
$M\gg\delta^{-1}$. **No measurement is needed for the first half:** $\lvert N\rvert$ points in $[0,1)$
force $\delta^{-1}\ge\lvert N\rvert\asymp Y^{1/2}$, so even with *perfect* spacing the inequality says
nothing for $M\ll Y^{1/2}$. Measured, it is worse — $\delta^{-1}/\lvert N\rvert^2 = 2.218, 2.147,
0.399, 0.794$, i.e. $\delta^{-1}\asymp\lvert N\rvert^2\asymp Y$, so the useful threshold is
$M\gtrsim Y^{1-o(1)}$; at $M=2000$ the bound is lossy by $6.7\cdot10^4$ to $9.8\cdot10^8$ and
$98$–$100\%$ of consecutive gaps lie **below** $1/M$, at which resolution the inequality cannot
separate the points of $N$ at all. Deleting the close pairs cannot rescue it, since essentially every
gap is below $1/M$ and one would have to delete a positive proportion of $N$. *(§350 states this
threshold as $M\gtrsim Y^{5/6}$; I could not reproduce that figure from its own measured
$\delta^{-1}\asymp Y$, which gives $M\gtrsim Y^{1-o(1)}$ — [`CHECKS6.md`](CHECKS6.md) C8. The verdict
is unaffected and in fact strengthened: both figures are hopeless against $M=2000$, and I state the
one I can derive.)* Consequently **point 48 does not follow from the mean square as the large sieve
supplies it**: per octave Cauchy–Schwarz gives $\ll\sqrt{\lvert N\rvert(1+\delta^{-1}/M)}$, which is
$Y^{1/4}$ only above $\delta^{-1}$ and $\lvert N\rvert/\sqrt M$ below it, and summing over octaves is
dominated by the smallest $M$ and totals $\asymp\lvert N\rvert = Y^{1/2}$. **The gap between the large
sieve and the truth is a factor $10^5$–$10^9$, and closing it is the whole content of K$''$.**

**(v) And the obvious route to K$''$ is dead by pigeonhole, not by measurement (§354, new here).**
**Lemma PC** reduces K$''$ to a pair count exactly — $\sum_{m\le M}|T_m|^2 = M|N| +
\sum_{x\ne x'}D_M(u_x-u_{x'})$ with $D_M$ the Dirichlet kernel, an **identity**, verified to
$1.2\cdot10^{-13}$ — and *that is what kills the route*. Bounding the pair sum by absolute values **is**
the large sieve, and loses by the derived factor $|N|(1+\ln M)/M$, confirmed to $5\cdot10^{-7}$:
because $|N|$ points in $[0,1)$ put $|N|^2/M - |N|$ pairs within $1/M$ of each other **by pigeonhole
alone**, no bound that discards the kernel's sign can do better, whatever the arithmetic of $N$. The
consequence is the sharpest methodological statement this paper can make about its own open problem:

> **Every proof of K$''$ must exhibit cancellation *inside* a Dirichlet kernel over pairs of $N$.**
> No counting argument, however refined, can reach it.

This does **not** rule out a proof that keeps the kernel's oscillation (§354's own caveat (iv)); it
rules out the family of arguments that bound $D_M$ by $|D_M|$. Together with §5.1e(ii)'s dichotomy —
which rules out the two standard treatments of the indicator — the open problem is now bounded on
*both* sides: not by cutting $N$ up, not by expanding its indicator, and not by counting its pairs.

**5.1b The $(k,j)$ residual is an exact Bernoulli law, and there is no super-cancellation anywhere
(§§342, 344).** Two measured effects that earlier drafts carried as open — a nearest-neighbour
anticorrelation among passages, and a leftover cancelling "better than square root" — are now one
theorem and one artefact.

*Proposition R (§342; proved).* Along the band the sawtooth is sampled on a **rotation**: since
$\alpha_{x+1}-\alpha_x\equiv-\beta\pmod 1$ with $\beta = \{Y/x^2\}$, the normalised autocorrelation at
lag $h$ is

$$r(h) \;=\; 6B_2(\{h\beta\}) \;=\; 6\{h\beta\}^2-6\{h\beta\}+1,$$

three lines from $\psi$'s Fourier series and $\sum_m m^{-2}\cos(2\pi mu) = \pi^2B_2(\{u\})$.

*Corollary B (§342; proved).* On $x\in(X,2X]$ with $X=\sqrt Y$, $\beta$ ranges over $[1/4,1)$ with
density $\tfrac12\beta^{-3/2}$, so $\mathbb E\beta = 1/2$, $\mathbb E\beta^2 = 7/24$ and

$$\mathbb E\,r(1) \;=\; 6\cdot\tfrac{7}{24}-6\cdot\tfrac12+1 \;=\; -\tfrac14\quad\textbf{exactly}.$$

Measured $-0.2504, -0.2497, -0.2501$ at $10^9, 10^{10}$ and the held-out $10^{12}$, with lags $1$
through $10$ reproduced from **no free parameter**, largest error $7\cdot10^{-5}$. Two readings of the
measurement are corrected by it: the correlation's range is **not one** (in $x$, $r(3) = +0.107$ and
$r(5) = -0.073$, both predicted to three decimals — range-one was an artefact of coarse-graining, a
passage being $\approx47$ values of $x$), and the apparent drift towards $-1/2$ is **not a drift**,
since $-1/4$ is exact and scale-free. $-1/2$ is not a limit the data fail to reach; it is a different
number from a theorem.

*Proposition BC (§344; proved).* On a general block $(X,cX]$ the same calculation gives

$$\mathbb E\,r(1) \;=\; g(c) \;=\; 1-\frac4c+\frac2{c^2}+\frac2{c^3},$$

with $g(2) = -1/4$, a unique minimum at $c^{\ast} = \tfrac12(1+\sqrt7)$ where
$g = \tfrac{67}{27}-\tfrac{28\sqrt7}{27} = -0.2622606\ldots$, and $g(c) > -\tfrac12$ for every $c$.
**So no block reaches $-1/2$: the block parameter cannot give a power saving**, and the band's own
$c = 2$ is within $5\,\%$ of the best any block can do. (The exact value of the minimum is given here;
§344 reports it numerically.)

*The exact variance, and the dissolution (§344).* For a sum of $n$ consecutive terms, Parseval gives
two equal closed forms,

$$V(\beta,n) \;=\; \frac{6}{\pi^2}\sum_m\frac{1}{m^2}\frac{\sin^2(\pi mn\beta)}{\sin^2(\pi m\beta)}
\;=\; n+12\sum_{d<n}(n-d)\,B_2(\{d\beta\}),$$

the second being Proposition R assembled into a block variance. **The writing $V\approx n(1+2\sum\rho)$
is simply wrong for a rotation**, since $\sum_d r(d)$ does not converge — $r(d)$ oscillates without
decay and Ostrowski makes $|S_n|$ polylogarithmic, hence sub-linear rather than $\sqrt n$. What the
earlier measurements saw is that **$V$ is heavy-tailed in $\beta$**: median $V/n = 0.267, 0.0575,
0.0104$ at $n = 10, 100, 1000$ while the mean stays $O(1)$, so mean/median runs $2.07, 7.77, 39.3$,
carried by rare $\beta$ near small-denominator rationals where the rotation nearly closes. Since
$\mathbb E B^2$ is a mean and a typical $\lvert B\rvert$ a median, the mismatch is
$\sqrt{\text{mean}/\text{median}} = 2.33$–$2.44$ at $n = 47$ and $2.99$–$3.24$ at $n = 100$.
**Accordingly this paper makes no claim of residual super-cancellation**: the factor $2.2$–$2.8$ that
two earlier sections carried is this artefact, and real window sums give $Q = 0.21, 0.20, 0.13$,
reproducing the effect from a pure rotation carrying no arithmetic at all.

**5.1c How point 48's deficit is localised: four axes, not a product (§§284, 324, 339, 342, 345).**
The deficit between the blind bound and the truth is now localised four ways, and the four must be
read as **four different axes, never multiplied**: blind-versus-true at one $Y$ (§284), averaging over
$Y$ (§324), statistics of $k$ (§324), and within-$Y$ $x$-adjacency (§§339, 342). Two of the four are
constants — $1.10$ for the averaging and $\sqrt2 = 1.41$ for the adjacency. The other two are not
factors at all and must not be presented as such: **the $8\,\%$ sign-bias item is a null** (no
computable statistic of $k$ was found above that detection floor, which is an absence), and **§284's
triangle inequality is an exact identification** of the deficit's mechanism. A null and an
identification each close their degree of freedom, which is why the conclusion stands; but the
sentence "every degree of freedom is priced, and each is a constant" is wrong on two of its four
entries and is not used here. One further caution: §339's passage-level $1.26$ and §342's $\sqrt2$ are
**the same effect** — the passage figure is the $x$-adjacency figure diluted by coarse-graining, so
$\sqrt2$ is the price and $1.26$ an underestimate — and no line anywhere multiplies them.

**And the project's three square-root demands are two (§328, restated for K$'$).** The fragment law
$|B_{\rm frag}| \asymp c_f\sqrt\ell$ (§5.4 below) and Hypothesis K$'$ are **the same demand in different
variables** — and under K$'$ this is *more* nearly true than it was under K, since both are now
square-root cancellation of a signed sum over its own index rather than one being a decay in a
transform variable — a signed
sum of sawtooth or phase terms attains its square-root value — and the middle level, across $j$ within
one $k$, is measured at median $0.744$. **Square-root cancellation is measured at three nested levels
and proved at none.** The third demand, that $|\Delta| \asymp \sqrt{|S|}$ be *computable* without
enumerating its terms (§7), is different in kind. The honest summary is that the barrier case and the
positive programme together rest on **one analytic conjecture and one computational conjecture**, not
on three.

In this frame the Farey system is one-dimensional with no curvature, so decoupling and efficient
congruencing do not apply *by hypothesis*; and the exact energies $E_2(0) = 0.998\cdot2N^2$, $E_3(0) =
0.994\cdot6N^3$ say the frequencies carry no rigidity a count could use. The scale $K_0 \asymp
Y^{1/6}$ recurs as the price in three independent coordinates — the $R$-direction of the cell weights
(234), the moment ladder after its one dispersion gain (248), and the complete coprime sum (254); the
variance-identity form of this coincidence claimed in 251 was **retired** by 253 and the "five
coordinates" count was refused by h234, which is why three is the honest number.

#### 5.3 Decompositions cannot be the mechanism

**Proposition 10 (Theorem C; proved, section 275).** With $S_A = \sum_{r\in A}B_r$, $Q_A = \sum_{r\in
A}B_r^2$, $T_A^2 = \sum_YS_A^2/\sum_YQ_A$, $w_A = \sum_YQ_A/\sum_YQ$ and $P =
\sum_YS_AS_{A^c}/\sum_YQ$, every partition satisfies

$$w_A(T_A^2-1) + w_{A^c}(T_{A^c}^2-1) + 2P = T^2-1 ,$$

from $S = S_A+S_{A^c}$ and $Q = Q_A+Q_{A^c}$ alone. The conjecture "no cut can expose cancellation the
whole does not show" is therefore **true and vacuous**: it constrains the triple, never a member. What
it forbids is *inferring* a bound on the whole from a sub-population. Empirically the compensation
sits in the weights: $|2P|$ is $0.006, 0.147, 0.286$ of the deficit, so the fragment sub-null is a
genuine internal property of a population carrying about one sixth of $\sum B^2$.

#### 5.4 Size was never the obstruction

Over $10^{10}$–$10^{13}$ the realised narrow sum satisfies $\mathrm{rms}(S)/\mu \approx Y^{-0.14}$
($0.0297, 0.0180, 0.0122$, three independent data sets). **The sum is already a power below the main
term; what is missing is a pointwise statement.** The triangle-inequality bound over the
contiguous-run decomposition is $\Theta(\mu)$, with a held-out $10^{13}$ at $0.09379$.

The elementary limit object is $\Theta(Y^{1/4})$ fragments of length $\Theta(Y^{1/6})$, with $\rho =
\ell/k < 1$ proved for every fragment ($0$ of $238$ and $0$ of $984$), and weight tending to $1$:
$(1-w_{\rm frag})/w_{\rm frag} = Q_{\rm bulk}/Q_{\rm frag} \asymp Y^{-1/6}$.

**Status, revised by §320.** The measured input now has an error bar and the direction has a lower
side:

- the bulk bracket decays as $k_b^{-1/2}$ with fitted exponent $\mathbf{-0.5176 \pm 0.0596}$ over
  five scales $10^8$–$10^{12}$ (bootstrap over $Y$, 2000 resamples; $-1/2$ is $0.29\sigma$ away and
  the derived full-Raabe $-1$ is excluded at $\mathbf{8.1\sigma}$), the law holding to $3.8$ % across
  two different $Y$-window conventions. **Correction of record:** the constant is $\mathbf{0.667 \pm
  0.012}$, not section 276's $0.617 \pm 0.014$, because 276 divided one fork's $Q_b$ by another's
  $N_b,\ell_b$ across different samples; and 276's "flat to $2.2$ %" should read $3.8$ % (one
  convention) or $7.8$ % (all runs, including random $Y$).
- the missing side of $N_{\rm frag} \asymp Y^{1/4}$, $\ell_{\rm frag} \asymp Y^{1/6}$ is the **lower**
  one, and it is now partly proved: $|B_r| \le \ell_r/2$ termwise gives $N_f\ell_f \ge
  2\sum_{\rm frag}|B_r| = 2s_f\mu$ (ratios $3.52$–$7.18$, held out $5.52$–$8.03$), which with the
  proved caps sandwiches $N_f \in [\Omega(Y^{1/6}), O(Y^{1/4})]$ and $\ell_f \in [\Omega(Y^{1/12}),
  O(Y^{1/6})]$. The remaining slack grows at $+0.0758$ per decade against $1/12 = 0.0833$, so **the
  gap to $\Theta$ is exactly the square-root cancellation law $|B_{\rm frag}| \asymp c_f\sqrt\ell$**
  ($c_f = 0.353, 0.361$ measured, not proved) — the same demand Theorem N makes.

Even granting it, by Proposition 10 the yield is $|C_{\rm nar}| = o(\sqrt{\sum_rB_r^2})$ in mean
square over $Y$, which gives all but $o(1)$ of $Y$ — what the companion already has. The pointwise
upgrade still needs a moment of order $2s \ge 6$ (capped at $s \le 3/2$), or a short-window increment
(the admissible window keeps $\rho = 0.81$ of the variance), or a structural bound the elementary
picture does not contain. §284 now says which: **not coefficient-blind, and in the $k$-sum.**

**5.3 Which of this paper's measurements the test grid could have faked, and the reporting convention
it forces (§§349, 352, new here).** §349 found that the standing warning *"the first piece of the band
is the extreme of every statistic"* is conditional on $c = Y - x_0^2$ being small, and that every scale
$10^{2k}$ is a **perfect square**, with $c = 0$ exactly. §352 audited the exposure and the result is
mostly a *removal* of doubt, which is why it belongs in the paper rather than only in the log.

- **Two structural identities clear most of it.** $(x_0+1)^2 > Y$ gives $0\le c\le 2x_0$ for **every**
  $Y$ ($0$ violations over $200\,000$ random $Y$, max $c/x_0 = 1.99998$), hence at the first piece
  $\beta-1 = c/x_0^2 \le 2/x_0$ and $1/\lVert\beta\rVert = x_0^2/c \ge x_0/2 \gg \ell$. So **the band
  top always sits within $2/x_0$ of an integer rotation step, for every $Y$**, and the rotation cannot
  close on a piece: measured $V/n^2$ is exactly $1.000000$ at $c=0$ and $0.9906$–$0.9967$ (median
  $0.9948$) over $13$ random $Y$, held out $0.99568$ at $10^{13}$. **§5.1b's band-top findings
  (Propositions R, BC and the $(\ln n)^2$ law) need no side condition** — the perfect square is the
  boundary case of a law, not an artefact of it.
- **One effect is genuinely exposed, and the condition is wider than §334 stated.** Since
  $Y = (x_0+t)(x_0-t) + (t^2+c)$, membership of $S_-$ needs $t^2+c\equiv\text{small}\pmod{x_0}$, which
  has solutions near $\sqrt{kx_0-c}$ for **any** integer $k$ — so the exposed family is
  $g := \mathrm{dist}(c, x_0\mathbb Z) < x_0/M$, of which §334's $c = o(x_0)$ is the $k = 0$ case.
  Inside it the first-piece/interior ratio of $\lvert S_-\rvert/\ell$ has median $\mathbf{3.25}$
  ($n=5$); **outside it, median $\mathbf{0.93}$ ($n=9$, range $0.68$–$1.44$) — no excess at all.**
- **The grid's fault is *even* powers of ten, not powers of ten.** $10^{2k}$ is a perfect square and
  $10^{2k+1}$ is not: held out, $Y = 10^{13}$ has $g/(x_0/M) = 23.1$, far outside the family, and a
  ratio of $0.805$. §346's giant partial quotient $a_1 = 2\,395\,053$ is at $10^{13}$, hence a fact
  about the band top and not about the grid.
- **Two controls in the log are not controls**, both named in advance by §352: §334's $Y = 10^{12}+1$
  and $Y = 999\,999\,999\,989$ (the latter has $c/x_0 = 1.99999$ but $g = 10$ against a threshold of
  $19\,230$) both sit *inside* the family, which is why both reproduced the same figure. No conclusion
  of §334's changes — it rests on its own derivation and its $c/x_0$ sweep, not on the controls.
- **§5.1d is untouched by all of this**: §353 verified that the $c=0$ case is indistinguishable from
  three random $Y$ with $c/X = 0.61, 1.19, 1.60$ on the harmonic medians, the flatness in $m$ and the
  $|T_1|$ suppression. The grid condition does not reach $T_m$.

> **Reporting convention this paper adopts.** Test at random $Y$ uniform in a dyadic range, and
> **report $g/(x_0/M)$ beside every first-piece figure, flagging any draw below $1$.** The flag is
> necessary and not decorative: **$13.5\%$ of random $Y$ at $10^{12}$ land in the exposed family**
> (against a derived $\approx 2/M = 0.154$), so a random grid is not automatically safe — it is only
> *diagnosable*. §352 checked that the recommended grid introduces no bias of its own: $c/x_0$ is
> uniform on $[0,2)$ to max deviation $0.0208$ over $2000$ draws, and a bulk statistic agrees between
> the two grids to $1.1\%$ ($0.4991$ against $0.5047$).

### 6. The self-similarity of the near-divisors — now a theorem

Idea 50 asked for the fixed-point statement as a theorem. Section 293 found its claim **false as
stated** (the shell is tapered); section 314 proves the corrected form. With $r = Y\bmod x$, $t(x) =
\min(r,x-r)$, $\mathrm{ND}(Y,M) = \{x\le A: M\,t(x)<x\}$ and $\mathrm{Shell}(Y,H) = \{x\le A: t(x)\le
H\}$:

**Theorem SS (section 314).**

**(i) Tapered shell identity (proved, unconditional — and it is section 293 item 3's Theorem ND2,
stated there in the same words and proved there with $0$ failures of $104\,400$; §314 adds the
density argument, the window-coordinate reading and the forbids/permits analysis, not the identity).** $x\in\mathrm{ND}(Y,M)$ **iff** $x \mid N$ for
some $N$ with $|N-Y| < x/M$. *Proof.* The multiples of $x$ nearest $Y$ lie at distances $r$ and
$x-r$, so $\min_{x\mid N}|N-Y| = t(x)$, and $M\,t(x)<x \iff t(x)<x/M$. $\square$ Hence the
exceptional set is the shell whose half-length **at $x$** is $x/M$, growing linearly in $x$ — not the
uniform shell of half-length $\sqrt Y/M$. ($0$ failures of $2\,879\,964$ in three implementations;
$0$ of $13\,032\,582$ held out.)

**(ii) The two densities (derived constants; exact in the mean over $Y$ only).** $\mathrm{ND}$ has
local density $2/M$, **constant in $x$**; the shell has $2H/x$, falling like $1/x$. At the idea's
uniform window $H = A/M$,

$$\frac{\mathbb E_Y|\mathrm{Shell}(Y,A/M)|}{\mathbb E_Y|\mathrm{ND}(Y,M)|} \;=\; 1+\ln\frac M2 ,$$

both size formulas being section 293 item 3's. **The expectation is over $Y$** — §314 wrote
"exactly" without naming what its $\mathbb E$ averages over, and §325 showed the difference bites:
the ratio relative to $1+\ln(M/2)$ has median $0.9902, 0.9853, \mathbf{0.8909}, \mathbf{0.7914}$ at
$Y\approx10^8$ for $M = 32, 100, 316, 1000$, and $1.0040$–$1.0291$ at a held-out $10^{13}$ where the
counts are large. Reproduced here with an independent seed: median $1.054$ (spread $0.975$–$1.158$) at
$M = 100$ against median $0.801$ (spread $0.528$–$1.411$) at $M = 1000$, where the window $2A/M$ is
only $20$ points (`CHECKS2.md` item 6) — so there are **two** sources of pointwise deviation, finite
window size and divisor-richness, and the constant's real evidence is at large counts.

**What (ii) actually needs, and why it is not a fixable gap (Proposition R1, §325; proved).** For
$M \ge 2$ at most one $n$ per $x$ has $x \mid Y+n$ with $|n| < x/M$, so

$$|\mathrm{ND}(Y,M)| \;=\; \sum_{|n| \le A/M}\#\{x : x \mid Y+n,\ M|n| < x \le A\} \qquad\textbf{exactly}$$

($0$ failures of $6$ in §325, and $0$ of $6$ reproduced here in exact integers). The right-hand side
is the divisor counts of the integers $Y+n$ in prescribed ranges over a window of length $2A/M$ around
$Y$ — *the shell of a longer window, which is the very object the theorem is about*. Unconditionally
one gets the upper bound $|\mathrm{ND}(Y,M)| \le \sum_{|n|\le A/M}d(Y+n) \ll (A/M)Y^{o(1)}$; the
**lower** bound, which is the direction every cost floor needs, is pointwise equivalent to
equidistribution of $Y \bmod x$ and is unavailable at an individual $Y$. Revision 1 filed this
constant as resting on "$t(x)/x$ behaving uniformly, which is itself what Theorem N is about"; the
sharper and correct statement is that it rests on the theorem's own object one window up.

**(iii) Resolution–window duality and the fixed point.** $M\cdot H = \sqrt Y$ exactly, with $H = 1$
at $M = A$, where the set collapses to the divisors of $Y$ — but this is **the coupling $H = A/M$ of
(ii) restated, true by definition**, not an independently proved fact, and revision 1 listed it among
the unconditional results as if it were one (§326, O8(b)). *Within the model*, resolving a window of
length $h$ requires $M \ge \sqrt Y/h$: the duality is a statement about the set, and "resolving"
imports the model's one-unit charge (§325, O4).

**(iv) The two branches and the exact crossover.** In the model of §286 Prop 3, either $M \ge \sqrt
Y/h$ and the harmonic term alone is $\ge\sqrt Y/h$, or the unresolved set is the tapered shell of a
window of half-length $\sqrt Y/M > h$ — *a problem of the same shape on a longer window*. Their
balance is $\min_M[M+2A/M] = 2\sqrt2\,Y^{1/4}$ at $M^{\ast} = \sqrt2\,Y^{1/4}$ (Theorem ND3), so in
**window** coordinates the fixed point is

$$H^{\ast} \;=\; \frac{A}{M^{\ast}} \;=\; \frac{Y^{1/4}}{\sqrt2},$$

exactly $1/\sqrt2$ times the degree-$1$ Farey cell $\ell_1 = Y^{1/4}$ — **so the
Coppersmith–Howgrave-Graham lattice range sits precisely at the self-similar point**. Measured on the
full integer $M$-grid at $1.0183$ and $1.0021$ times $Y^{1/4}/\sqrt2$ ($24$ random $Y$ each), held out
at $0.9875$. (All four displayed identities re-derived symbolically in `CHECKS.md` and again in
`CHECKS2.md`.) **Unlike (ii), the balance point is sharp pointwise**: §325 attempted to break it on
the full integer grid and withdrew the objection — median $1.0679$, IQR $[0.990,1.145]$ at $10^8$ and
median $1.0071$, IQR $[0.966,1.083]$ at $10^{10}$, held out $0.976$–$1.037$, with the boundaries not
competitive by exact count ($\mathrm{cost}(M=1) = 12540$ and $\mathrm{cost}(M=A) = 12557$ against a
floor of $316.7$ at one $Y \approx 1.25\cdot10^8$). One caveat: the integer argmin **ties** at up to
four values of $M$, so (iv) locates the minimum without claiming a unique minimiser.

**(v) Necessity, not reduction.** Inside the approximate-and-round model the step is a necessity —
parity at resolution $1/M$ requires resolving every element of $\mathrm{ND}(Y,M)$ at $\ge1$ unit each
— direction *parity $\Rightarrow$ shell*. The converse (a shell oracle giving window parity in polylog
extra) is **not** established, so this is **not a reduction between problems**; outside the model it
is an analogy of shape only. Section 293 was bitten by exactly this distinction on idea 26's claim
(a), and the same care is owed here.

**What it forbids:** within the model, any recursion whose window length is non-decreasing — each
branch-1 step walks *away* from its base case. **What it permits — within the approximate-and-round
model, and for a polylogarithmic target cost — and only this: exactness, not finer approximation.**
The qualifier is not decoration: the exclusivity is the complement of the forbidding clause, which is
model-internal, and two further routes sit *outside* the theorem rather than being forbidden by it —
the decision form (§304) and the parity form (§136) change the **object**, and (iv) is explicitly
about *exact* parity. What **is** unconditional is the positive half, below. $\mathrm{ND}(Y,M)$ is *defined* by the rounding tolerance; an exact primitive has no
tolerance and no exceptional set, so the recursion never starts. **The wall is a property of
rounding, not of the hyperbola** — and the degree-$d$ ladder is the only architecture that takes that
escape, priced at a class number at $d = 2$.

**The bite is asymptotic, and this was a registered clause that failed.** At $h = \ln^2Y$ the branch-2
cost $\sqrt Y/h$ exceeds the project's own $Y^{1/3}$ baseline only from $Y\approx10^{20}$: the ratio
runs $0.0635, 0.0875, 0.1310, 0.1638, 0.3420, 1.0159$ at $Y = 10^8,10^{10},10^{12},10^{13},
10^{16},10^{20}$. At every scale this project computes at, the "forbidden" branch is **cheaper** than
the baseline. The same crossover appears in section 298's own failed clause, and it belongs in the
statement.

**Honest limit of the analogy, and part (v) corrected.** Idea 50's last sentence — that the
near-divisors are the "primes" of the lattice problem and their distribution the same question one
level down — is **an analogy, not a theorem**: the near-divisors have **constant** intensity $2/M$
(mean gap $M/2$ to within $0.6$–$10$ % at random $Y$, confirmed at three scales), whereas the primes
have intensity $1/\ln x$. With no logarithmic thinning, the gap-*growth* question that defines the
prime problem does not arise one level down, which is exactly where the analogy would have had to
hold.

**But "the gaps are those of a Poisson process" is wrong, and this is a correction of record
(§325, O5).** $\mathrm{Var}/\mathrm{mean}^2$ of the gaps is $\mathbf{1.565}$–$\mathbf{1.596}$
overall and $\mathbf{1.853}$–$\mathbf{1.892}$ in the top octave at a held-out $Y = 10^{13}$, against
$1$ for Poisson, and the effect is **monotone in $\gamma = Y/x^2$ wherever it appears and grows with
$Y$ at fixed $M$** ($0.74$–$0.83$ at $10^8$, $0.93$–$1.05$ at $10^{10}$, $1.57$–$1.60$ at $10^{13}$).
§314 saw $1.486$ at this scale and called it "located, not established"; the octave gradient settles
it. The correct statement is **constant intensity with clustered spacings**, concentrated where
$Y/x^2 \approx 1$ — the three-distance structure of §285 item 4 seen in the gap law. Clustering
leaves the mean density untouched, so (ii) and (iv) stand and only (v) changes. (Different object
from §316's per-piece $S$, which that section found Fourier-structureless; no contradiction.)

### 7. Bulk repair, and the one hole in the case

Sections 286 and 293 both left the same clause owed: *"ND3 assumes one unit per unresolved point; a
method that batches them is not covered, and nothing here rules one out."* Sections 316 and 318
settle what the hatch contains. The result is **weaker than a closed hatch and stronger than an open
one**, and the paper should say so in that order.

**7.1 Theorem BR (section 316; proved).** On the degree-$2$ piece, with $D = x_0^3$, $r_t =
Y(x_0^2-x_0t+t^2)\bmod D$, $S_\mp$ the points within tolerance $1/M$ of each end and $S = S_-\cup
S_+$, the quantity a bulk repair must produce is $R(S) = \sum_{t\in S}\psi(P(t))$, and

$$R(S) \;=\; \frac{\Delta}{2} + E, \qquad \Delta = |S_+|-|S_-|, \qquad |E| \;\le\; \frac{|S|}{M}.$$

*Proof.* On $S_-$ write $r_t/D = s'\in[0,1/M)$, so $\psi = s'-\tfrac12$; on $S_+$ write $r_t/D = 1-s$
with $s\in(0,1/M)$, so $\psi = \tfrac12-s$. Summing gives the displayed form and each remainder sum
lies in $[0,|S|/M)$. $\square$

**The coefficient is $(1-1/M)/2$, not $1/2$ — Proposition BR4 (§333).** Revision 2 said the threshold
$2\sqrt\ell$ "is a corollary, not a measurement", substituting $|S| = 2\ell/M\,(1+o(1))$ into the
theorem's own bound $|E| \le |S|/M$. That step replaces an actual count by its mean, which is the very
move Lemma CC (§329) identifies as a direction error elsewhere in this paper, and $|S|$ overshoots its
mean by up to $1.86$ in measurement (§332). The threshold is nevertheless right, for a different and
better reason. Write $r_t/D = u_t/M$ on $S_-$ and $1 - u'_t/M$ on $S_+$ with $u, u' \in [0,1]$, and
centre both sums in Theorem BR:

$$R(S) \;=\; \frac{\Delta}{2}\Bigl(1-\frac1M\Bigr) \;+\; E', \qquad
E' = \frac1M\Bigl[\sum_{S_-}\bigl(u_t-\tfrac12\bigr) - \sum_{S_+}\bigl(u'_t-\tfrac12\bigr)\Bigr],
\qquad |E'| \le \frac{|S|}{2M},$$

since $\sum_{S_-}u_t = |S_-|/2 + \sum_{S_-}(u_t-\tfrac12)$ and likewise on $S_+$, so the shift is
exactly $-\Delta/(2M)$. The systematic part of the remainder has been absorbed into the integer, and
what is left is centred. Then $|E'| < \tfrac12$ iff $|S| < M$, i.e. $M > \sqrt{2\rho\,\ell}$ with
$\rho = |S|M/(2\ell)$, and the measured $\max\rho = 1.86$ gives $M > 1.93\sqrt\ell$. **So
$M \ge 2\sqrt\ell$ suffices, with one measured input in place of a mean** — where the uncorrected
coefficient needed $4\sqrt\ell$, and where revision 2's derivation needed the mean itself.

This matters beyond the constant, because the uncorrected coefficient *fails* at the operating point
$M = \sqrt\ell$ that Proposition 3's table is computed for: there $|E| \ge \tfrac12$ on $8.0\,\%$ of
pieces at $10^8$ and $4.0\,\%$ at $10^{10}$ (§332), while $|E'| < \tfrac12$ at $0$ of $75$ pieces over
three scales, maximum $0.3585$ against $0.7988$ (§333). A repair must be exact at every piece, so with
the coefficient $1/2$ the collapse was not available at the table's own $M$ at all. **So at and above
the balance point the whole near-integer repair is the single integer $\Delta$.** The measurements remain worth quoting
as a check of the identity rather than of the threshold: median $|E| = 0.0068, 0.0024, 0.0024$ and
$0.00023$ held out; the identity itself $0$ failures of $352$ and $0$ of $24$ held out, and
re-verified independently on $12$ pieces at three $Y$ in exact rationals, **0 failures, max $|E| =
0.082$** (`CHECKS.md`).

**The second term collapses too, and more simply (Proposition BR2, §327; proved).** Proposition 3
charges two $\Theta(\ell/M)$ terms and $S$ is only the near-integer one; the floor-mismatch set $F$ is
genuinely different at the error-$1$ cut ($|F\setminus S|$ is $96$ % of $|F|$, and $|F|/\ell =
0.2497, 0.2506, 0.2512, 0.2504$ reproduces Proposition 2's $1/(d+2) = 1/4$ to three decimals at four
scales), while at the error-$1/M$ cut $F \subseteq S_-$ outright ($0$ of $95$ pieces). Either way the
constant sign of the Taylor error gives $\sum_t(\lfloor Q\rfloor-\lfloor P_d\rfloor) =
(-1)^{d+1}|F|$: **a single integer with no remainder term, so the remainder-class count is $1$, not
merely $O(1)$** (§2, Proposition 3; verified there to $d = 6$, at a divisor-aligned $x_0$, and here at
$d = 2$ with $0$ failures of $11\,806$ points — jump set exactly $\{-1,0\}$ and $\sum = -|F|$ in all
$8$ pieces, `CHECKS2.md` item 5). **But the two integers are not two problems (§331).** $\Delta$ is open as stated. $|F|$ is not: by

$$|F| \;=\; \sum_{t<\ell}\bigl\lfloor P_d(t)\bigr\rfloor \;-\; \sum_{t<\ell}\Bigl\lfloor\frac{Y}{x_0+t}\Bigr\rfloor$$

(**Proposition F1**, immediate from BR2's constant sign; $0$ failures of $87$ pieces, $310\,037$
points) the second sum **is** the object the ladder exists to compute, so modulo (H1) — the quadratic
floor-sum primitive, which §289 shows is equivalent to a class number — computing $|F|$ and computing
the degree-$d$ piece are interreducible in $O(1)$ operations. The question "can the mismatch total be
computed cheaply" is **the ladder's own question restated**. Its main term is free ($\sum_t\delta(t)$
has a closed form, symbolic difference $0$, and it *derives* Proposition 2's $1/(d+2)$ as
$\int_0^1u^{d+1}\,du$ rather than measuring it), and what remains is the difference of two sawtooth
sums inside a window of width $\Theta(\sqrt\ell)$ — **§288's per-piece floor reached from the
opposite direction**. So the enumeration floor stands exactly as long as (H1) and (H2) stand, and
**the barrier case rests on two objects, not four**. No lower bound is claimed: an equivalence is not
a $\Theta(\ell)$ proof, and nothing forbids a non-enumerative $|F|$ any more than §318 forbade one
for $\Delta$.

**The family is bounded at both ends (12/12 exact).** At $M = 1$ every $t$ qualifies, $S = [0,\ell)$
and $R(S) = \Psi$, the whole sawtooth sum — so a bulk primitive **uniform in $M$ contains the exact
primitive (H1)** at that end and cannot be cheap for all $M$. At $M = D$, $S$ is exactly the integer
points. The hatch lives only in the interior, which is where the balance point sits.

**7.2 Two of the three mechanisms are dead (measured, section 316).** *Telescoping*: with $F(S) =
\max_k|\sum_{t\in S}e(kt/\ell)|/|S|$, the ratio of $F(S)$ to the same statistic on a uniformly random
subset of equal size has median $1.0215, 1.0291, 0.9871$ and $0.9990$ held out — **$S$ is as
structureless as a random set**, and positional uniformity holds at $\chi^2$ $p>0.05$ in
$90.5$–$100$ % of pieces, confirming section 312 from a second implementation. *Bounded cover*: the
number of maximal runs divided by $|S|$ has median $\mathbf{1.0000}$ (minimum $0.9756$), so every
element is isolated and an interval cover needs $\Theta(|S|)$ pieces; section 300's "a certificate
reaches at most one Farey cell" is the same statement in cell coordinates. **Both figures are for
the band and not for its first piece** — see §7.2a, which this revision adds and which contradicts the
second of them there.

**7.2a The first piece of the band is not generic, and three of this paper's measurements were read
off batches that begin with it (§§334, 335).** Every batch behind §§288, 293, 314, 316, 325, 327, 331
and 332 tiles pieces upward from $x_0 = \lfloor\sqrt Y\rfloor$ at $Y = 10^k$. That first piece is
special, and elementarily so. Writing $Y = x_0^2 + c$ and reducing mod $x_0^3$ — which kills $x_0^4$
and $x_0^3t$ —

$$r_t \;=\; x_0^2\,(t^2+c) \;-\; c\,x_0t \;+\; c\,t^2 \pmod{x_0^3},
\qquad \frac{r_t}{D} \approx \frac{(t^2+c)\bmod x_0}{x_0},$$

so when $c = o(x_0)$ every $t$ with $t^2 < x_0/M$ satisfies $t^2 \bmod x_0 = t^2 < x_0/M$ and lies in
$S_-$ **by force**. The forced set is an *interval* of length $\lfloor\sqrt{x_0/M}\rfloor$ — measured
against that formula at six scales as $27/26.7$, $61/60.9$, $139/138.7$, $317/316.2$, $720/719.8$,
$1638/1637.4$, and making up $77$–$84\,\%$ of $|S_-|$. Hence

$$\rho \;=\; \frac{|S|M}{2\ell} \;\approx\; 1 + \frac{\sqrt{x_0M}}{2\ell} \;=\; 1 + \frac{Y^{1/28}}{2},$$

**unbounded**: measured $1.560, 1.856, 2.083, 2.365, 2.648, 3.037$ at $Y = 10^8 \ldots 10^{18}$, with
the ratio to the law rising monotonically $0.794 \to 0.950$. The effect is **not** divisor richness
($60$ divisor-aligned pieces on each of two highly composite $Y$ give $\max\rho = 1.197$ and $1.272$,
*tamer* than random pieces) and **not** $Y$ being a square (the non-square controls agree to three
decimals); it recurs wherever $c/x_0$ is near an integer. Three consequences, all of which this
revision carries rather than hides:

1. §7.1's threshold is **void at that piece** — $\rho$ is unbounded there — and the uncorrected
   remainder reaches $|E'| = 0.5263, 0.6266, 0.7311$ at $Y = 10^{14}, 10^{16}, 10^{18}$.
2. §7.2's *bounded cover* figure is **false** at that piece in its own cut and its own
   $M = 4\sqrt\ell$: runs$/|S| = 0.429, 0.464, 0.455$ at $Y = 10^{10}, 10^{12}, 10^{14}$, longest run
   exactly $\lfloor\sqrt{x_0/M}\rfloor = 24, 50, 108$. One interval covers half of $S$ there.
3. But the piece costs nothing, because the forced set is an interval **known in advance** on which the
   modulus is inactive, so $\psi(P(t))$ is a polynomial in $t$ and

   $$\sum_{t<T}\psi \;=\; \frac{(T-1)T(2T-1)}{6x_0} - \frac{T}{2} + \frac{cT}{x_0}
   - \frac{c(T-1)T}{2x_0^2} + \frac{c(T-1)T(2T-1)}{6x_0^3}, \qquad T = \lceil\sqrt{x_0/M}\,\rceil,$$

   exact in $O(1)$ arithmetic operations ($0$ failures against the direct sum in exact rationals at
   five $Y$). With the segment removed, $|E'| = 0.0019, 0.0029, 0.0010$ at the three scales where it
   had exceeded $\tfrac12$. **No extra integer count is needed.**

So the statement that survives is: *at and above the balance point the whole near-integer repair is the
single integer $\Delta$, together with one closed-form term at the one piece of the band where an
initial segment of $S$ is forced.* The honest reading of items 1 and 2 is not that the hatch reopens —
one structured piece out of $\asymp\sqrt Y/\ell$ cannot carry a method, and the floor binds on the
rest — but that **the project's standard test scale is its own worst case for these statistics**, which
had previously been read as divisor richness and has nothing to do with $d(Y)$.

**7.3 The hole: computing $\Delta$ (section 318).** The survivor is an identity for the total, and
here the paper must be exact about what is and is not known.

- **The only exact linearisation is strictly worse than enumeration, and priced.** Linearising
  $\gamma t^2$ to tolerance $1/M$ needs $N_{\rm sub} = 2\gamma\ell^2M$ sub-pieces, which with
  $\gamma\ell^3 = x_0$ at the operating point $M = 4\sqrt\ell$ is (the *threshold* is $2\sqrt\ell$ by
  §7.1; $4\sqrt\ell$ is §318's chosen operating point and the constant $8$ below is tied to it)

  $$\frac{N_{\rm sub}}{\ell} \;=\; \frac{2Mx_0}{\ell^2} \;=\; \frac{8\sqrt Y}{x_0} \;\ge\; 8,$$

  **with equality exactly at the band top** $x_0 = \sqrt Y$ and growing as the piece moves down the
  band (measured medians $17.1$–$17.3$, minimum $8.0$; held out median $24.2$, law to $3.2$ %;
  reproduced here to $0.2$ %, `CHECKS.md`).
- **No exact splitting exists (proved).** Translation preserves the quadratic coefficient, so an exact
  reduction needs $Ys^2\bmod D$ linear in $s$, and the longest arithmetic-progression prefix of
  $Ys^2\bmod D$ is **exactly $2$ in $24$ of $24$ pieces** — the trivial length. The same holds for the
  cubic $Yt^3\bmod x_0^3$ that governs $|F|$: prefix exactly $2$ at **all $87$ pieces** (§331), so the
  three-distance route fails identically on both integers. With §287's involution
  closing the reciprocity route, the sub-piece route is the only exact one and it loses.
- **The linear baseline is genuinely fast**, which is what makes the comparison sharp: four Euclidean
  `floor_sum` calls, $O(\log D)$, $0$ mismatches in $2408$ cases, at most $48$ descent steps.
- **No lower bound, and two reasons there may never be an easy one.** $\Delta$ is one integer of
  $O(\log\ell)$ bits, so no information bound can exist, and by §307 a one-number input has no
  combinatorial dimension along which to lay out a hard instance. **A refinement against this
  project's own interest:** section 316's claim that $\Delta$ "is the section 285/289 object" holds
  only at the $M = 1$ **end** of the family; at a fixed $M$ above the balance point $\Delta$ is a
  quadratic-congruence count in a short interval, of the same *type* but **not shown equivalent**, so
  the operating point inherits no hardness. $|\Delta| \asymp \sqrt{|S|}$ (median $|\Delta|/\sqrt{|S|}
  = 0.7071, 0.7071, 0.5774$; held out $0.7746$) makes a polylog $\Delta$ an exact square-root
  cancelling signed count — the same demand Theorem N makes one level up, and an analogy, not a bound.

**7.4 The three non-enumerative routes, priced (section 321).** Section 318 named three routes it had
not priced; all three fail, **and none yields a lower bound**, so the hatch stays open exactly where
318 left it.

| route | what binds it | margin | expensive or **circular** |
|---|---|---|---|
| Gauss-sum completion | the frequency count is $\Theta(\ell)$, **not** $\mathrm{polylog}$ | ties enumeration read generously; $\ell\cdot\mathrm{polylog}$ or $\ell^2$ read honestly | expensive — **circular only at a divisor-aligned cut point**, where no finite frequency count returns $\Delta$ at all |
| CHG lattices on the short-interval congruence | $D/M$ targets, and the form is rank $1$ | dead twice over | expensive |
| $\varepsilon$-accurate engine $+$ exact correction | accuracy is free, the correction **count** is everything | circular | **circular** |

The distinction in the last column is §326's and it matters: *an expensive route can be rescued by a
faster primitive, a circular one cannot*. Exactly one of the four is circular outright.

Two details are worth carrying, because they sharpen rather than repeat §318. First, **the margin is a
factor $\sqrt\ell$, not $\ell\log D$**: the registered logarithm does not exist, since the per-point
Gibbs errors *cancel* across $t$ instead of adding, and the frequency count is governed by the closest
approach $d_{\min}$ of $r_t$ to a window edge — $\mathrm{corr}(\log H^{\ast}, \log(D/\pi d_{\min})) =
0.9106$, held out $0.9501$, with $d_{\min} \approx 0.149\,D/\ell$, which is *why* the law is linear.
Median $H^{\ast}/|S| = 13.25$ ($19.00$ held out), against $|S| = \Theta(\sqrt\ell)$. Second, **at a
divisor-aligned cut point the completion does not converge at all**: no finite frequency count returns
$\Delta$ exactly ($0.9864, 0.9939, 0.9979$ at $H = 10^3, 10^4, 4\cdot10^4$). With **0 edge hits in 720
random pieces** this is not generic — it is the same adversarial divisor-aligned $x_0$ that §286 item
3, §312 and §317 each met, now reached from a third direction. Route 2's failure is worse than
registered: roots per target are not $O(1)$ but have maximum multiplicity $480, 1000, 572$ at $x_0 =
60, 100, 143$, with only $3.2$–$21.3$ % of residues hit at all, so $t\mapsto r_t \bmod x_0^3$ is
massively non-injective.

**7.4a What is left of the mismatch branch, read as a composition (§332).** The two halves of §7.1
and §7.2's successor can be asked a sharper question than either was asked alone: if Proposition BR2
says the exceptional correction is one integer, and Proposition F1 says that integer *is* the piece,
does the mismatch branch say anything at all? It is **not** circular: BR2 bounds the correction's
*output* — one integer, one-sided, $\le\log\ell$ bits — while F1 locates its *cost*, equal to the
piece's given (H1). A problem with a one-integer output and unknown cost is an ordinary counting
problem, not a contradiction. But the branch is **empty of barrier content**: BR2 withdraws an
argument, F1 is the definition of the correction rearranged, and neither forbids anything. What
remains is architectural and conditional — *given* (H1), no approximate-and-round decomposition at a
cut with Taylor error $\le 1$ reduces the piece to a strictly easier correction — and since §289 makes
(H1) at $d = 2$ class-number equivalent, the conditional is on an object nobody can compute. The
mismatch branch therefore contributes nothing to the case in either direction, which is why §7.1's hole
is *one* object and not two.

One consistency check of the chain is worth recording, because it was not obvious and it holds. The
cut that §7.1 and §7.2 work at, and the cut Proposition 3's table is computed for, are the **same**
cut: at the self-consistent $C = 1/2$ cut $\ell = \ell_1^{6/7}$ the maximal Taylor error is
$(\ell/\ell_1)^3 = \ell_1^{-3/7} = \ell^{-1/2} = 1/M$ exactly for $M = \ell^{1/2}$ (verified to five
decimals at three scales), so "error-$1/M$ cut" and "$C = 1/2$ cut" name one object and the operating
point is $M = \sqrt\ell$. One identification does **not** survive: a $\Theta(\sqrt\ell)$ window at the
error-$1$ cut is $\asymp Y^{1/6}$ while the per-piece floor at the table's cut is $\asymp Y^{1/7}$ —
different exponents, with $\ell_1/\ell_M = 2.40, 2.99, 3.73$ growing in $Y$ — so the two must not be
quoted as the same floor from opposite directions.

**Consequence, stated plainly.** Points 49 and 50 rest on one gap: *a non-enumerative exact
evaluation of a quadratic-congruence count in a short interval* — the signed count $\Delta$, together
with the primitives (H1)/(H2) onto which the second count $|F|$ collapses (§331). The owed clause of sections 286 and 293 does not
hide an unexamined route — four routes have now been priced and all four fail — and the case is
neither stronger nor weaker than it was on 26 December. **But it is not closed, and no result here
forbids a fifth route.** A barrier paper that omitted this would be worthless.

### 8. Randomness inside the computation

**Proposition R (section 311; proved, two lines).** Let $A$ be randomised and always correct, and let
$L(Y)$ be a *per-execution charge*: for each $Y$ a set of obligations every correct execution must
discharge at cost $\ge 1$. Then $\mathrm{cost}(A(Y,r)) \ge L(Y)$ for every coin string $r$, hence
$\mathbb E_r[\mathrm{cost}] \ge L(Y)$. **Randomness can average over an obstruction indexed by a
choice the algorithm makes, never over one indexed by the input**, because $Y$ is quantified outside
the coins.

| floor | kind of argument | binds Las Vegas | binds Monte Carlo |
|---|---|---|---|
| ND3 $2\sqrt2\,Y^{1/4}$ (§293.4) | per-execution charge | **yes** | no |
| per-piece $\ge\ell^{1/2}$ (§286.4) | ~~information / output size~~ **enumeration charge** (§§316, 327) | **yes** | ~~yes~~ **no** |
| near-divisor $\Theta(\sqrt\ell)$ (§288.3) | per-execution charge | **yes** | no |
| Theorem S (§302) | constraint on the *representation* | **yes**, per realisation | yes |
| §284 Prop 1 | what a coefficient-blind *estimate* can prove | not a cost floor | — |
| Corollary G (§104) | **upper** bound, hull-walk cost law | not a lower bound | — |

**The struck row is a change revision 1 did not draw, and it goes against this project.** Revision 1
withdrew the output-size reading of the per-piece floor in §7.1 and left this table's row calling that
same floor "information / output size", binding Monte Carlo. Once the reading is withdrawn for both
terms (§§316, 327) what is left is an **enumeration** charge — a per-execution charge, in the exact
sense of Proposition R — so by this table's own classification it binds Las Vegas and **not** Monte
Carlo, like ND3 and the near-divisor floor above it. **The withdrawal therefore costs the barrier case
its only Monte-Carlo-proof cost floor**, leaving Theorem S as the sole entry that survives bounded
error, and Theorem S constrains the representation rather than the computation. Two further entries
correct the paper's own habit of calling everything a floor: §284's Proposition 1 is a statement about
estimates, and Corollary G is an upper bound. **Yao's minimax is redundant, not
inapplicable** — it is the tool for a floor proved only in the worst case over inputs, and there is
none here; each holds at every $Y$. The quantifier lemma also kills the one rescue idea 44 named: a
random query point avoids the divisors of one $Y$, but point 48 is already a $\forall Y$ statement.

Where randomness does help is exactly one place and it is bounded: the cut point $x_0$. The bad set is
thin and exact ($P(x_0\mid Y) = 8.0\cdot10^{-4}$), at a divisor-aligned $x_0$ the harmonic route fails
for every $M$ with tail deficit **exactly $\tfrac12$ per integer point**, and the payoff is median
rather than tail maximum — a factor $7.7$ at $10^8$, $15.2$ at $10^{10}$, and **nothing in any
exponent**. Note also that Li's published algorithm is itself Las Vegas (§315: *"The randomization is
isolated to the factorization of $N^{9/28+o(1)}$ integers: if their divisor counts are supplied, the
remaining computation is deterministic"*), so the rule's admission of Las Vegas is consistent with the
record; §311 proposes the sharper form, that a random step is admissible iff its output carries a
certificate checkable inside the step's budget.

### 9. The analytic side: what a zero-based formula cannot do

**Theorem S (section 302; proved by sign counting).** Let $S:[X,2X]\to\mathbb R$ be non-decreasing,
constant between consecutive points of a finite jump set $P$, every jump $\ge J>0$. Let $A = E+R$ be a
zero-based formula of height $T$, size $D$ and remainder $\eta$ — $E(u) = \sum_jP_j(u)e^{\lambda_ju}$
real-valued with $|\operatorname{Im}\lambda_j|\le T$ and $D = \sum_j(\deg P_j+1)$ — and suppose
$|A(\ln x)-S(x)| \le \theta$ for every $x$ with $\operatorname{dist}(x,P)\ge\Delta$, where
$\theta+\eta<J/20$. With $N^{\ast} = \#\{p\in P:\text{both adjacent gaps}>10\Delta\}$ and $\Delta\le
X/4$,

$$2N^{\ast}-1 \;\le\; D + \frac{T\ln2}{\pi}, \qquad\text{hence}\qquad T \;\ge\; \frac{\pi}{\ln2}\bigl(2N^{\ast}-1-D\bigr) .$$

The coefficients are **arbitrary**, so the class covers every linear functional of the zeros of height
$\le T$, not only the classical formula; hence $T \gg X/\log^2X$ for any resolution $\Delta \ll \log
X$. Section 302 also shows the route idea 35 names first — Bernstein's inequality — **provably cannot
do it**, because it converts a jump requirement into a bound on $T$ only given control of $\sup|B|$
that the problem does not supply. ($\pi/\ln2 = 4.5323601$, re-derived here.)

**The decision form does not escape it (section 304).** The decision's alternation count is exactly
$2\#\{\text{gaps}\ge h+1\}$ and the least separating bandwidth equals the number of prime-free runs,
so the decision form saves **exactly $e^{-h/\ln X}$** and is vacuous precisely where that factor is
large; emptiness costs a factor $\ln Y$ more than existence. Together with the measured resolution law
(§5, $T \approx 1.5x$) and the information rate of §308, rung D now has $\Theta(x)$ from three
independent sides.

### 10. The function-field side note

Section 239 observed, exhaustively over all $Y$, that at the top of the band in $\mathbb F_q[t]$ the
statistic $|S_1(Y)| = q^{n/2}$ for **every** $Y$ — the truncated reciprocal's $(n+1)$-th coefficient is
a bent function. Section 319 **proves** it by a one-pass triangular cascade, and obtains the Walsh
transform in closed form, not merely its modulus: the top-half variables occur only linearly and never
together, the coefficients are triangular with $A_{n+1-k} = 2b_k + P_k(b_1,\dots,b_{k-1})$, and summing
over the top $\lfloor n/2\rfloor$ variables yields that many orthogonality deltas, each worth $q$,
which solve successively and uniquely because $\operatorname{char}\ne2$ — **odd prime powers
included**, since the Gauss-sum step needs only $\sum_{v\in\mathbb F_q}\psi(cv) = q\cdot\mathbf
1\{c=0\}$ together with $2$ invertible (§322, O4/O5 withdrawn). Characteristic $2$ degenerates
totally ($A_n = 2b_1 \equiv 0$, so $\theta$ loses $b_n$ entirely); the degeneracy is confirmed at all
five cases tested, but §319's spectral value at $(q,n) = (2,4)$ is **wrong** — the spectrum is
$\{0,64\}$ with support $4$ of $16$, not $16$ (§322, O6; reproduced in the main session with exact
cyclotomic reduction). **The bridge back to §239's measured statement is observed, not proved**
(§322, O7): §239's statistic is a sum over monic $x$ of degree $n$ and the bentness is a statement
about one coefficient map, so the identification is an empirical match, not a derivation. Section 322
refereed the whole with an independent implementation, held out $(q,n) = (9,4)$, and returned **minor
revision**.

**It earns no point and bears on points 48–50 only negatively**, which is why it sits here rather than
among the barriers. Idea 38 proposed $\mathbb F_q[t]$ as a test bed where circuit lower bounds might be
provable, and §305 disproved that three times over — most sharply by the observation now in §0, that
scanning with a polylog irreducibility test solves the function-field analogue outright. What the
identity contributes is a mechanism for §305's reading that the structure $\mathbb F_q[t]$ has and
$\mathbb Z$ lacks is **a rigidity, not a bound**: joint linearity of the truncated reciprocal in the
top half of its coefficients is a feature of truncation in $\mathbb F_q[s]$, and it is why §239's
$\mathbb Z$-analogue is false.

## Corrections

The method is part of the result: a retired claim is listed, not deleted. Each was caught by an
independent re-derivation at a different scale or with a different *model*, never by re-checking
arithmetic.

**From 26 December** (five claims, unchanged from the first version of this note):

| claim | retired by | what was wrong |
|---|---|---|
| variance identity $v = c'\ln2/(2K_0^2)$ (251) | 253 | true constant $v = 0.1604\pm0.0011$, $20.5\sigma$ away; the "match with $K_0$" was circular |
| Erdős–Turán reduction (252) | 255 | the display bounds the first harmonic by the higher ones; counterexample $1+\cos2\pi\varphi$ |
| the main-term constant as new (257) | 260 | it is $c'\ln2 = 0.4800343$, already in the repository |
| between-band cancellation (262) | 263, 275 | max $\mid$corr$\mid\le0.24$: no covariance to cancel with |
| Theorem L, "the ladder needs only $c<1$" (266) | 268, 273 | it charged every piece the length of the *shortest* piece |

**From 27 December** (new to this revision):

| claim | retired by | what was wrong |
|---|---|---|
| the factoring barrier for point 50 | **294** | a $D$-oracle does not factor: the $d$-oracle returns exactly $4\,d(s)$ on every coprime query ($0$ failures of $400$), one distinct value, so it carries no information; and the informational reading was wrong too, since $\log_2 d(Ys) = O(\log n/\log\log n)$, the same order the factorisation needs. **Withdrawn, not weakened.** *This note never asserted it* — the barrier lived in the plan and in sections 142/184 — so nothing is removed here; it is recorded so that it is not reintroduced. |
| $\Delta$ "is the section 285/289 class-number object" (316) | **318** | true only at the $M = 1$ end of the family; at a fixed $M$ above the balance point it is of the same type but not shown equivalent, so the operating point inherits no hardness |
| the $-3.28\sigma$ sign bias in $\Delta$ (316) | **318** | a naive-SE artefact: $\Delta$ at different $M$ on one piece is nested and correlated ($r = 0.45$–$0.74$), understating the SE by $1.47$–$1.50$; the naive $z = -2.78$ becomes $-1.89$, and across $30$ random $Y$ the per-$Y$ means scatter exactly as nominal (ratio $1.0045$). Both the section's own explanation (divisor-richness) and §318's registered one (the $r_t = 0$ asymmetry, worth $10^{-12}$) are refuted |
| "the heavy harmonic tail is driven by divisor-aligned $x_0$" (312) | **317** | at a held-out random $Y$ with $0$ divisor-aligned $x_0$ and $0$ integer points the tail is still $\max/\mathrm{median} = 644$; the cause is **near-divisors**, and dropping divisor-aligned pieces moves the slope by $+0.01$ |
| the bulk constant $0.617\pm0.014$ and "flat to $2.2$ %" (276) | **320** | a cross-sample quotient (one fork's $Q_b$ over another's populations); the constant is $0.667\pm0.012$ and the flatness $3.8$ % (one convention) or $7.8$ % (all runs) |
| "no network; `references/` holds nothing on them" (this note's own closing line) | **313, 315** | `references/Li_2609.29949.pdf` is now in the repository and has been read verbatim; Hiary's Theorem 1.1 was read at the source; the class-number exponents are corroborated twice |

**New in revision 2** (five, all against revision 1 itself):

| claim | retired by | what was wrong |
|---|---|---|
| Theorem SS (ii)'s "$= 1+\ln(M/2)$ **exactly**", and revision 1's listing of (iii) among the unconditional results | **325, 326** | (ii) is exact **in the mean over $Y$** and §314 never said what its $\mathbb E$ averages over; pointwise it is $0.79$–$1.03$, and by Proposition R1 proving it needs the theorem's own object. (iii) is the coupling $H = A/M$ restated, **definitional**, not independently proved |
| "near-divisor gaps are those of a **Poisson** process" (314, repeated in revision 1 §6) | **325** | constant intensity, **clustered** spacings: $\mathrm{Var}/\mathrm{mean}^2 = 1.60$ overall and $1.89$ in the top octave at a held-out $10^{13}$, monotone in $\gamma$ and growing with $Y$. Only part (v) is touched |
| the threshold "$M \ge 4\sqrt\ell$ … $\mid E\mid<1/2$ in $100$ % of $127$ pairs" quoted as **evidence** (316, revision 1 §7.1) | **326**, then **332**, **333** | §326 replaced the measurement by a derivation; **that derivation substitutes the mean $\mid S\mid = 2\ell/M$ into $\mid E\mid \le \mid S\mid/M$**, which is Lemma CC's own error class and which measurement contradicts ($\max\rho = 1.86$). The threshold $2\sqrt\ell$ is right and is **re-derived in §7.1 from Proposition BR4's centred remainder**, with $\rho \le 1.86$ as one measured input. Revision 2's "with its proof" is withdrawn |
| "above the balance point" as the collapse's range, with coefficient $1/2$ (316, revisions 1–2 §7.1) | **332**, **333** | with coefficient $1/2$ the collapse **fails at the table's own operating point** $M = \sqrt\ell$, on $8.0\,\%$ and $4.0\,\%$ of pieces. Proposition BR4's coefficient $(1-1/M)/2$ holds there ($0$ of $75$, max $0.3585$). The range is **at and above**, not above |
| the bounded-cover figure "median runs$/\mid S\mid = 1.0000$, minimum $0.9756$" as covering the band (316, revisions 1–2 §7.2) | **334** | **false at the first piece of the band**, in that section's own cut and $M$: runs$/\mid S\mid = 0.429, 0.464, 0.455$, longest run exactly $\lfloor\sqrt{x_0/M}\rfloor$. One interval covers half of $S$ there; see §7.2a |
| the adversarial piece identified as **divisor-aligned $x_0$** (286 item 3, 312, 316 P6, 317, 321, 324) | **334** | divisor alignment is **tamer** than a random piece ($\max\rho = 1.197, 1.272$ on two highly composite $Y$, $60$ pieces each). The adversary is the **first piece of the band**, where an initial segment of $S_-$ is forced; it has nothing to do with $d(Y)$ |
| "the entire contribution of **the exceptional set** is one integer" (316, revision 1 §2) | **326, 327** | $S$ is only the near-integer one of Proposition 3's two $\Theta(\ell/M)$ terms. O10(b) feared the withdrawal was narrower than claimed; **it is wider**: the mismatch term also collapses, at *both* cuts and *every* degree, by the constant sign of the Taylor error (BR2) |
| the per-piece floor listed as "**information / output size**", binding Monte Carlo (§8 table, revision 1) | **this revision, from §§316 and 327** | the same floor whose output-size reading §7.1 withdraws. With the reading gone it is an **enumeration charge**, hence per-execution, hence **not** Monte-Carlo-proof — so the case keeps no bounded-error cost floor but Theorem S. Revision 1 withdrew the reading in one section and kept its consequence in another |
| "$\partial_k^2 g \asymp Y^{1/3}$" as the relevant second derivative (284) | **328** | that is $k\,f(k)$; the phase in $e(\cdot)$ is $f(k) = 2\sqrt{Y(nk+j)/k}$ with $\lvert f''\rvert \asymp 1.5\sqrt Y/k^2 \asymp Y^{1/6}$. The verdict is unchanged — van der Corput still returns $Y^{1/4}$, worse than trivial — but from the right phase |
| ND3 (293.4) and the per-piece floor (288.3) **as derived** | **329** | both evaluate the balance at the **mean** count, and $\min_M$ is concave, so as derived each bounds the mean cost from *above*. A **direction** error, not the quantifier error §325 and §311 together suggest; repaired by concentration, which gives the floors pointwise with their exponents and $1-O(Y^{-1/8})$ in place of their constants |
| "$\lvert F\rvert$ is the same open question as $\Delta$ one term over" (327, and this revision's first draft) | **331** | $\lvert F\rvert$ is **not a second unknown**: by Proposition F1 it equals the quadratic floor sum minus the piece, so modulo (H1) it *is* the piece. The case is **reduced**, not weakened — the open edge is $\Delta$ together with (H1)/(H2), two objects rather than four |
| §319's characteristic-$2$ spectrum at $(q,n) = (2,4)$, and its bridge to §239 | **322** | the spectrum is $\{0,64\}$ with support $4$ of $16$, not $16$; and the step from the proved bentness to §239's measured statistic is **observed, not proved** |

**New in revision 4** (seven, five of them against revision 3 or its own sources):

| claim | retired by | what was wrong |
|---|---|---|
| "**reachable by nothing known**: no exponent pair, no $A$- or $B$-process, no stationary phase" (328 item 4, revision 3 §5) | **343**, and **284** before it | a regression. §284 already concluded *"Exponent pairs are not inapplicable; they apply"*. Every known pair applies and gives a positive $\delta$; BI's own pair gives $\delta = 1/336$, worse than the classical $1/84$. The obstruction is the weight's total variation, not inapplicability |
| the phase's derivative law read as an **obstruction** to exponent pairs (328) | **343** | $f^{(r)}\asymp F/k^r$ on a dyadic block *is* the admissibility hypothesis ($0$ of $108$ blocks violating the falsifier, $0$ of $36$ held out) |
| $K_1/\sqrt Y\to\zeta(3/2)/8 = 0.3266$ (340) | **345** | the derivation sums the large-$n$ approximation $\tfrac12n^{-3/2}$, wrong at $n = 1$ ($0.5$ against $0.2929$), overshooting by $1.3063$. The limit is $4\zeta(-\tfrac12)(2^{-1/2}-2)+2-2\sqrt2 = 0.246671637$ |
| "the leftover cancels $5$–$25\times$ better than square root" (335), and the factor $2.8$ owed as unexplained (342) | **337, 344** | one draw quoted as the effect's size, then a **median statistic read against a mean-scaled null**: the mismatch is $\sqrt{\text{mean}/\text{median}}$, and a pure rotation with no arithmetic reproduces it |
| $V\approx n(1+2\sum\rho)$, hence $\sum\rho\approx-0.39$ (337) | **344** | for a rotation $\sum_d r(d)$ does not converge; $\lvert S_n\rvert$ is polylogarithmic, sub-linear rather than $\sqrt n$, so the linear model does not apply |
| "every elementary degree of freedom is priced, **and each is a constant**" (the evening's own headline) | **345** | wrong on two of four: the $8\,\%$ sign bias is a **null** and §284's triangle inequality an **identification**; neither is a factor, and §339's $1.26$ is §342's $\sqrt2$ diluted, never a second factor |
| the $N^{\beta^2/d}$ threshold attributed to **Howgrave-Graham 1997**, and Hafner–McCurley's $L[1/2,\sqrt2]$ called **heuristic** (288, 313, 321) | **341** | the degree form is Cohn–Heninger's Theorem 5 at $m = 1$ (the ACD theorem itself is CaLC 2001, not the 1997 paper); Hafner–McCurley's bound is a Las Vegas expected time **proved under ERH**. At $d = 1$ nothing computed changes |
| **Hypothesis K$'$ as the load-bearing conjecture** (revision 5 §5.1d, on §347) | **350** | Theorem N never consumes the pointwise bound: $W$ is spread uniformly across dyadic octaves, so Cauchy–Schwarz per octave suffices and what the proof consumes is the **mean square**, K$''$ — strictly weaker, and measured true at $1.22$–$1.42$ |
| K$''$ stated with an **unquantified** $Y^{\varepsilon}$ (350) | **this revision**, CHECKS6 C3 | the exponent is not free: $Y^{1/4+\varepsilon/2}\log Y = o(Y^{1/3})$ **iff $\varepsilon < 1/6$** — twice K$'$'s $1/12$, because it enters through a square root. The same quantifier defect revision 5 corrected in K$'$ |
| "K's left side **is** the true harmonic $T_m$, so the test is implementation-independent" (347 item 1) | **353** | the identification needs $u_x$ linear in $x$ on a passage; the true/model ratio is $0.998, 1.001, 1.004$ at $m = 1,2,3$ and collapses to $0.32$–$0.49$ out to $m = 100$ at three independent $Y$. So item 2's flatness at $m\le2000$ lies wholly outside the range where the objects agree and cannot refute K; **item 3, the weight's collapse, is the refutation and suffices alone** — the section proves in item 3 what it relies on the contrary of in item 1 |
| "the harmonics sit **exactly on** the random-phase floor" (347) | **353** | that compares a measured *median* with the null's *rms*. The Rayleigh median is $0.83255\sqrt{\lvert N\rvert}$ (control $0.8315$); the measured medians sit $1.12$–$1.29$ above it and the second moment is $1.368, 1.496, 1.420$. The excess is real, lives inside $Y^{\varepsilon}$ and threatens nothing — but it **is** K$''$'s constant, and the phrase should not be repeated |
| exponent pairs "apply and **fall short**", without qualification (343, revision 5 §5.1a) | **350** | they fall short **on $N$** and *succeed on the interval*: at $y = m$ rather than $y = Y^{1/3}$ the pair $(1/2,1/2)$ proves $\ll(\sqrt m + 1/\sqrt m)Y^{1/4}$, so the obstruction is the indicator $1_N$ and nothing else |
| the first piece as "the extreme of every statistic", and the grid fault as **powers of ten** (334, and five briefs of 27 December) | **349, 352** | the condition is $g = \mathrm{dist}(c, x_0\mathbb Z) < x_0/M$, of which $c = o(x_0)$ is the $k=0$ case; outside the family the excess is median $0.93$ over nine $Y$. Only **even** powers of ten are exposed ($10^{2k}$ is a perfect square, $10^{2k+1}$ is not), and $\lvert\beta\rvert$'s band-top findings need no condition at all since $0\le c\le 2x_0$ always |
| the large-sieve threshold as $M\gtrsim Y^{5/6}$ (350 item 5) | **this revision**, CHECKS6 C8 | not reproducible from §350's own measured $\delta^{-1}\asymp\lvert N\rvert^2\asymp Y$, which gives $M\gtrsim Y^{1-o(1)}$. The verdict is unaffected and strengthened; the figure I can derive is the one stated |
| the constant $1.4$ as **the Rayleigh mean square**, i.e. a prediction rather than an excess (350, 353, and this revision's own first draft) | **355** | the diagonal alone gives exactly $M\lvert N\rvert$, so $R$'s null expectation is $\mathbf{1}$; the measured $1.4$ is a real $+40\%$ **off-diagonal** contribution, bounded by the $\lvert N\rvert/M\approx50$ a clustered set would give. The Rayleigh computation is true and is a **restatement of the measurement, not a mechanism**. Mechanism open: not short-range in $m$, not divisibility |
| K$''$ stated "for every dyadic $M \le M_0$" with **$M_0$ never defined** (350) | **355** | the bound is false for large enough $M$ — $R_{\rm oct}$ falls from $1.4$ to $1$ once $M\gtrsim2\lvert N\rvert$ — so without a cutoff K$''$ implies nothing. Fixed to the cutoff of Theorem N's harmonic expansion. **Three nights running**, a hypothesis of this project has carried a quantifier that does not carry its conclusion: K over $m$, K$'$ over $\varepsilon$, now $M_0$ |
| the mechanism of the $1.4$ recorded as **open** (353, 355, and this revision's own draft) | **354** | located: the off-diagonal is carried **entirely by cross-passage pairs** at separation $d^{\ast} = 0.74\ell \asymp Y^{1/6}$, the Farey-cell scale ($d^{\ast}/\ell = 0.699, 0.751, 0.741, 0.761$; cross-passage share $0.99$–$1.18$), with same-passage pairs contributing $-0.03$ to $+0.01$. What is still open is only **why $d^{\ast}$ sits at $0.74\ell$** |

**One reconciliation rather than a retraction (§317).** Section 286 fitted the harmonic count's
exponent at $0.981$ and section 312 measured $1.1053\pm0.0411$ on a full-band tiling, reporting it as
$3\sigma$ above. **There is no conflict**: 286 pooled over three scales at a fixed cap in restricted
$x_0$ windows, 312 fitted within one scale on a tiling, and the criterion formula is identical.
Pooling alone costs $0.093$ of slope (median $M/\ell$ falls with $Y$ while $\ell$ rises, so one line
is fitted through three offset clouds), and below $\ell\approx6$ the statistic hits its own
discreteness floor — median $M_{\rm stable}/\ell$ is **exactly $0.500$ at $\ell\in[2,4)$** because
$M = 1$. No cell of the $2\times2$ is $2\sigma$ above $1$. **What the barrier case should quote is
neither fitted slope but exponent $\mathbf1$, linear, with the tail quoted separately as a level**
($\max/\mathrm{median} = 308$–$867$ on tilings; three censored pieces at $10^{10}$; pieces with
$x_0\mid Y$ failing at every $M$). Since §286 item 4 needs only linearity, **no verdict changes**.

Two further corrections internal to this note's sources, unchanged: the run law $\ell^{1/3}$ of
section 264 is a two-population artefact, each population obeying $\ell^{1/2}$ (267); and the $1/\ell$
sign-bias law with constant $0.137$ (274) does not exist (275).

The requirement on the per-piece exponent was misstated four times in one day (266: $c<1$; 268:
$c<1/(d+2)$; 270: a batch factor $\ell^{1/4}$; 272: $c<(2d-1)/(3d)$), each time by reading a
non-binding term as binding, before Proposition 3 showed it was never a free parameter — and
Proposition 3's own justification has now been qualified in turn (§7.1).

## What a polylog method would have to break

| barrier | the assumption that would have to fail |
|---|---|
| Proposition 1 | that the method approximates $Y/x$ by bounded-degree polynomials at all; polylog forces degree $\gg \log Y/\log\log Y$, hence arithmetic input |
| Proposition 2 | that a piece can be cut by approximation error alone; exactness, not accuracy, sets the piece |
| Proposition 3 | that the answer can be produced without enumerating it — but note §7.1: above the balance point the output is **two integers**, $\Delta$ and $(-1)^{d+1}\lvert F\rvert$, so what remains is an enumeration floor, not an information floor, **for both $\Theta(\ell/M)$ terms** (§§316, 327); and the second integer is the piece itself modulo (H1) (§331) |
| Proposition 4 | that the method works scale by scale; the pinning $x\,A_2^{1/3} = Y^{1/3}$ is exact at every scale |
| Propositions 5, 6 | that the near-integer set is described by a finite gap alphabet; at degree $2$ it has $\Theta(\ell)$ gaps and the complete locators cost $\ge\ell$ |
| Proposition 7 | nothing to break: a polylog full-period primitive would solve a recognised hard problem (point 50) |
| Proposition 8 | that second moments suffice; the null is forced, so only a sign statement can help |
| Proposition 9 | that the weights enter through their absolute values; and by §284 the saving must sit in the $k$-sum, the $j$-sum being worth at most $1.42$ — what is left is **Hypothesis K**, measured true and reachable by nothing known (§328) |
| Proposition 10 | that a sub-population can carry the proof; a cut helps only in proportion to its weight |
| **Proposition 11** | that raising the degree helps at all: our output-size cap and Li's table cap both return to $1/3$, from the primal and dual sides |
| **Theorem SS** | that sharpening the approximation can work; the exceptional set is self-similar and only an **exact** primitive escapes it — *within the model, and for a polylog target*; part (ii) is an average over $Y$ (§325) |
| **Theorem BR, Proposition BR2** | **nothing yet** — this is the hole. A non-enumerative exact evaluation of $\Delta$ would break the whole case; four routes are priced and all fail (§§318, 321), and no bound forbids a fifth. $\lvert F\rvert$ is **not** a second front: by Proposition F1 it reduces to (H1), and four further routes fail on it (§331) |
| **Proposition R** | that internal randomness can help; it cannot move a charge indexed by the input |
| **Theorem S** | that the analytic side can be truncated; $T \gg X/\log^2X$ for any usable resolution, decisions included |

The two candidates left that are *not* coefficient-blind are the window parity of point 49 and the
rank-two input; the heavy tail behind section 259's objection (p99 $= 46$–$155$, driven by $\mid
S_{\rm tot}\mid \approx 0$) is where a pointwise break would have to come from.

## The limits of this paper

A barrier paper should be explicit about the reach of each of its own statements. Revision 1 graded
them along three axes — proved/measured, unconditional/model-internal, and read/recalled. **Revision 2
adds a fourth, forced by §325: pointwise or averaged over $Y$.** It is not a refinement but a
load-bearing distinction, because points 48, 49 and 50 are all *every-$Y$* statements, so a floor that
holds only in the mean does not bind them.

**Unconditional, outside any model of ours:** Theorem SS (i) — the tapered shell identity, which is
§293 item 3's; Proposition R1; Theorem S; Proposition R; Theorem BR and its $2\sqrt\ell$ threshold;
Proposition BR2; Proposition 9's focusing construction; Proposition 8's null; Proposition 10's
identity; Proposition 7 (classical); Proposition 11's exponent identity (exact rationals). *Removed
from revision 1's list:* Theorem SS (iii), which is definitional (§326), and the dangling part label
on Theorem BR, which §7.1 states as a single display with no numbered parts.

**Model-internal — all inside §286 Proposition 3, which charges $\ge1$ per harmonic and $\ge1$ per
undecidable point:** Theorem ND3's $2\sqrt2\,Y^{1/4}$; the per-piece $\Theta(\sqrt\ell)$ of §288;
Theorem SS (iv)'s forbidding clause and the exclusivity half of the thesis; Propositions 1 and 3's cost
tables. **These are the statements the hole of §7.3 touches**, since the charge they share is exactly
what a non-enumerative $\Delta$ or $|F|$ would evade. They are Las-Vegas-proof but **not**
Monte-Carlo-proof — and after §8's corrected row, *that now includes the per-piece floor as well*.

**Pointwise, at every $Y$:** Theorem SS (i) and (iv) (the balance point survived §325's attempt to
break it: median $1.007$, IQR $\pm8$ %, boundaries not competitive by exact count); Proposition R1;
Theorem BR; Proposition BR2 ($0$ failures over $227\,000$ points, the predicate asserted inside the
loop); Proposition F1 ($0$ failures of $87$ pieces) and with it the *derivation* of Proposition 2's
mismatch fraction as $\int_0^1u^{d+1}du$ rather than its measurement; Proposition 2's $1/(d+2)$ ($0.2497$–$0.2512$ at four scales); Theorem S;
Propositions 1 and 4.

**Averaged over $Y$, or derived at a mean — and here the audit of §329 corrects the diagnosis this
section would otherwise have given.** Three statements are involved and they are not the same fault.

1. **Theorem SS (ii)'s constant $1+\ln(M/2)$ is genuinely an average over $Y$** (median $0.79$–$1.03$
   pointwise, good to $3$ % only where the counts are large), and by Proposition R1 its lower bound is
   pointwise equivalent to equidistribution of $Y\bmod x$. This is a real quantifier gap.
2. **Theorem ND3 and the per-piece floor of §288 have a *direction* error, not a quantifier error**
   (§329, Lemma CC). Both evaluate the balance **at the mean count**; since $\min_M$ is concave,
   $\mathbb E_Y[\min_M(M+|\mathrm{ND}|)] \le \min_M(M+\mathbb E_Y|\mathrm{ND}|)$, so as derived each
   bounds the mean cost from **above**, in no mode a lower bound, until a lower bound on the count
   holding *simultaneously in $M$* is supplied.
3. **Averaging would not have been the defect even if it were one** (§329, Lemma IO). Refuting
   "polylog at **every** $Y$" needs the floor at **infinitely many** $Y$ — one per scale — so an
   average lower bound is *more* than enough, and the thinness of the hard set is irrelevant under the
   project's own exact-at-every-$Y$ rule. Revision 1 did not raise the question; a reader who raises it
   from §325 alone will raise it in the wrong place.

**What repairs items 1–2, and it repairs both: concentration.** $|\mathrm{ND}(Y,M^{\ast})|$ is a count
of size $\sqrt2\,Y^{1/4}$, so a $\sqrt{\text{count}}$ law predicts relative spread $\asymp Y^{-1/8}$;
measured $\mathrm{CV} = 0.1498, 0.1297, 0.0627$ at $10^8, 10^{10}, 10^{12}$ (held out) against the
Poisson $0.0841, 0.0473, 0.0266$, with fitted decay $-0.095$ against $-1/8$ at $\approx1.5\sigma$ — the
decay confirmed, the exponent consistent but **not pinned**, and the flat overdispersion factor
$2$–$2.7$ being §325's clustering. **So ND3 holds pointwise as $\bigl(1-O(Y^{-1/8})\bigr)\,2\sqrt2\,
Y^{1/4}$: the exponent $1/4$ is untouched and the *constant* is not a pointwise floor at finite $Y$**
(realised $c(Y)$ median $0.979, 1.008, 0.993$; worst $0.848$; below $1$ at two thirds of $Y$ at $10^8$).
§311's measured $Y^{-1/8}$ deficit and §325's "averaged" diagnosis are **the same $\sqrt{\text{count}}$
phenomenon**, which no section had connected.

**One reversal worth carrying:** the per-piece floor is the **less** concentrated of the two, not the
more ($\mathrm{CV} = 0.2441$ over pieces against $0.1498$ for $\mathrm{ND}$ at the same scale), because
a piece averages over $\ell$ points and $\mathrm{ND}$ over $A = \sqrt Y \gg \ell$. So where this
paper quotes a per-piece constant it is quoting the weaker of its two concentration statements.

**What all this costs the case: the exponents, nothing; the constants, everything.** No statement of
the form "every $Y$ costs at least $2\sqrt2\,Y^{1/4}$" is available — only $\Omega(Y^{1/4})$
pointwise, with the constant approached as $Y$ grows. Since every barrier here is an exponent claim,
**the case is not weaker**; but a reader must not quote the constants pointwise. §329's four
proposed amendments to §§293, 288 and 314 **were applied in the log on 27 Dec 2026** (commit
`4d4b43a3`), so revision 3's note that they were outstanding is itself now stale; this revision
presents ND3 and the per-piece floor in their repaired form at the three places it uses them, with
the constant marked as not pointwise.

**A hypothesis whose representation outlives its own validity range (§347 — a seventh axis, new in
this revision).** Hypothesis K was quantified over *every* $m \ne 0$, but the expression in which its
left side is *written* — the geometric-sum weight $w_{m,k}(j)$ — tracks the narrow-passage sum only for
$|m| \le m^{\ast} = 2$–$4$, collapsing to a worst per-passage error of $624$–$915$ at $m \ge 4$. So
outside a bounded range the hypothesis was not a false statement about the object; it was **not a
statement about the object at all**, and every "confirmation" of it had been collected at $m$-summed
quantities where the discrepancy is invisible. None of the six axes above catches this: it is not
proved-versus-measured (the measurements were sound), not model-internal in §286's sense (the model is
in the *statement*, not in the cost accounting), not read-versus-recalled, not pointwise-versus-averaged,
not a batch that is its own worst case, and not a median against a mean. The discipline it implies:
**for any hypothesis written through a representation, state the range on which the representation is
faithful, and never quantify the hypothesis more widely than that range.** This axis is also why K
looked simultaneously plausible and unreachable for days — plausible because it held where it was
tested, unreachable because outside that range it described a different sum. It is a close cousin of the
fifth axis (reading off the one place a statistic is extreme), but the extremity here is in the
*formulation*, not in the sample.

**A median statistic read against a mean-scaled null (§§337, 342, 344 — a sixth axis, new in this
revision).** Two findings were retired for one reason that none of the earlier axes catches: the
quantity measured was a *typical* size (a median) while the null that scaled it was built from a
*mean*. Where the underlying distribution is heavy-tailed — and $V(\beta,n)$ is, with mean/median
running $2.07, 7.77, 39.3$ as $n$ grows — the ratio alone manufactures a factor $2$–$3$ that reads as
cancellation. The remedy is cheap and is now required of any such claim in this paper: state which
moment the null uses, and compare like with like. This axis also explains why the effect "survived at
prime $x_0$" — the heavy tail is a property of squares in short intervals, not of the factorisation of
$x_0$, so a control varying $x_0$ could never have removed it.

**Read off a batch that is its own worst case (§§334, 335 — a fifth axis, carried from revision 3).**
Every measurement behind §§288, 293, 314, 316, 325, 327, 331 and 332 was taken on pieces tiled upward
from $x_0 = \lfloor\sqrt Y\rfloor$ at $Y = 10^k$, and §7.2a shows that first piece is the extreme of
every statistic involved, with a *derived and unbounded* margin $\rho \approx 1 + Y^{1/28}/2$. Two
figures in this paper are false there and are now marked (§7.1's threshold, §7.2's bounded cover); the
rest are safe because the piece is removable in closed form. A reader should treat **any** per-piece
constant in this paper as conditional on which pieces were in the batch, and should note that the
phenomenon had previously been attributed to divisor richness, which measurement now excludes. The
general lesson is methodological and is stated against ourselves: a band's endpoint must be tested
separately from a sample of the band, because a sampling scheme adopted to control cost can move the
measurement off the only place a statistic is extreme — which is exactly what happened here before the
endpoint was checked.

*Sharpened by §§349 and 352 (new here), and this is the half that was wrong in our own telling.* The
extremity at the first piece is **conditional**, and on a wider condition than §334 stated: it needs
$g = \mathrm{dist}(c, x_0\mathbb Z) < x_0/M$ with $c = Y-x_0^2$, of which §334's $c = o(x_0)$ is only
the $k = 0$ case. Outside that family the first-piece excess **vanishes** — median $0.93$ over nine
$Y$, against $3.25$ inside. And the grid's fault is not "powers of ten" but **even** powers of ten,
since $10^{2k}$ is a perfect square with $c = 0$ exactly while $10^{2k+1}$ is not. So this axis has
two distinct faces that must not be conflated: *a batch whose extremity lies at one endpoint* (within
a single $Y$), and *a grid of test points sharing an arithmetic accident* (across $Y$). The second is
the more insidious, because no amount of careful sampling **within** each $Y$ detects it, and because
the natural fix is not sufficient: **$13.5\%$ of random $Y$ at $10^{12}$ also land in the exposed
family**. Hence the reporting convention of §5.3 — a random grid is *diagnosable*, not safe, and
$g/(x_0/M)$ must be reported beside every first-piece figure. Two of §334's own controls fail this
test and are retired in Corrections.

**Measured, with no proof:** the square-root cancellation law $|B_{\rm frag}| \asymp c_f\sqrt\ell$
($c_f = 0.353, 0.361$) — which is precisely the gap between $\Omega$ and $\Theta$ in §5.4, so the
fragment orders are conditional on one measured law rather than open; **Hypothesis K$''$** — the
load-bearing conjecture, measured true at $1.417, 1.360, 1.404$ and $1.221$ held out and
reproduced to every digit by a third implementation, but **unproved, and its constant
unexplained**: against the correct null of $1$ (the diagonal alone gives exactly $M|N|$) the
measured $1.4$ is a real $+40\%$ **off-diagonal** excess, not the Rayleigh restatement it was
first taken for, and its mechanism is neither short-range in $m$ ($\rho_m(1) = -0.0056$
reconstructs $0.988$) nor divisibility; it is verified only for $M \le 2000 \lll M_0$, with one
octave sweep above that showing $R\to1$ as the algebra demands; **Hypothesis K$'$**, which implies it (their common predecessor K being
**refuted**, §§347, 353), and which §328
shows is the *same* law one variable up, measured at $Y^{0.093}$ against the $Y^{1/12}$ needed and, as
the true harmonics, at $1.19$–$1.33$ times $\sqrt{\lvert N\rvert\ln M}$ at the **maximum** over nine
$Y$ with no trend — evidence of the right
shape and no proof — and the
middle level across $j$ within $k$ at median $0.744$ — three nested levels measured, none proved; the
constants in Theorem SS (ii), which are averages over $Y$ whose pointwise lower bound is, by
Proposition R1, equivalent to equidistribution of $Y\bmod x$ at an individual $Y$ — revision 1 filed
them against "$t(x)/x$ behaving uniformly, which is itself what Theorem N is about", which names the
wrong object; the bulk decay exponent $-0.5176\pm0.0596$; the gap alphabet of Proposition 5; the
harmonic count's linearity (§317), where the honest quotation is "exponent $1$ within error" plus a
tail level; the near-divisor clustering ratio $1.60$/$1.89$ (§325), measured at one held-out scale
only.

**Recall, still not read at the source:** Bernstein's inequality and counting SETH as used in
§§302 and 307; Li's Sections 3, 6 and Lemma 10's proof. **No longer recall:** Li's method, statement
and AI disclosure, and Hiary's Theorem 1.1 (§§313, 315); and, as of §341, the four debts this
paragraph carried in revision 3 — each now cited, and three of the four corrected:

- *Divisors in intervals.* Coppersmith, J. Cryptology **10** (1997) 233–260 (EUROCRYPT '96 original),
  Theorem 4, read in full: the factorization is recovered, constructively, from the high-order
  $\tfrac14\log_2N$ bits of $P$. The lattice dimension is $2k\delta+\delta^2$ and **grows** like
  $\log N$ rather than being fixed, and the bound is a *relative* precision $|x_0| < P_0N^{-1/4}$,
  which equals an absolute interval $N^{1/4}$ only at $P\approx\sqrt N$ — precisely §288's case.
- *The $N^{\beta^2/d}$ threshold is misattributed.* The approximate-common-divisor theorem is
  Howgrave-Graham, **CaLC 2001**, LNCS 2146, 51–66, not his 1997 small-roots paper; and the form
  **with a degree** is not his at all but the $m = 1$ case of Cohn–Heninger's Theorem 5. At $d = 1$
  the two agree, so nothing §§288 or 321 computes changes.
- *Class numbers.* Shanks, Proc. Symp. Pure Math. **20** (1969) 415–440: $\lvert\Delta\rvert^{1/4+\varepsilon}$
  unconditional, $\lvert\Delta\rvert^{1/5+\varepsilon}$ under ERH. **Hafner–McCurley's $L[1/2,\sqrt2]$
  is not heuristic**, as §313 called it, but a Las Vegas expected time **proved under ERH** — which
  strengthens §4's point-50 barrier a notch and changes none of its verdict.
- *The twisted divisor-sum functional equation (§310).* Our display is correct **character for
  character**, including both phase assignments, and is now cited: Jutila, *Lectures on a Method in
  the Theory of Exponential Sums*, TIFR 80 (1987), Theorem 1.7, via Ernvall-Hytönen
  (arXiv:1409.6274) eq. (1). Two corrections come with it. The **name is wrong** — this is twisted
  **Voronoi** summation; Estermann's name belongs to the Dirichlet series $E(s,h/k)$, a separate term
  in the same paper. And the debt closes **in the negative**: the unconditional theorem's error
  $O(M^{1/2}\log M)$ is a factor $397, 1069, 2763$ **above the whole band count** at
  $10^8, 10^{10}, 10^{12}$, while the sharp theorem requires $k\le Y^{1/12}/1.31 = 3.54, 4.29, 5.20$
  against measured mean cell denominators $15.59, 21.92, 31.77$. **The one theorem with a usable
  error excludes the band by hypothesis; the one covering the band has an error larger than the
  band.** §310's own corrections — a single inverse residue rather than a Kloosterman sum, and the
  contraction criterion — are confirmed at the source.

**Section 321's routes are priced but not excluded**: each of the four is shown to cost $\ge|S|$, which
is a statement about those four constructions, not about every method.

**Three things a reader should not take from this paper.** First, that the barriers are about the
difficulty of counting primes: they are about counting primes *without testing candidates and without
error* (§0), and three sections now show the wall moves when either clause is relaxed. Second, that
the case for points 49 and 50 is complete: it has exactly one hole, named in §7.3 and now in two
instances, and that hole is where a polylog method would have to come through. Third, that the floors
are pointwise where they are quoted **with their constants**: ND3 and the per-piece floor are derived
at a mean count and hold pointwise only as $(1-O(Y^{-1/8}))$ times the stated constant, and Theorem
SS (ii)'s constant is an average over $Y$ outright. The *exponents* are pointwise throughout, which is
what the barriers claim — and by §329's Lemma IO an average floor would have sufficed in any case, so
this is a caution about quotation, not a weakening of the case.

## Validation

Independent re-derivations for **this** revision are in [`CHECKS2.md`](CHECKS2.md), with the scripts
[`chk1.py`](chk1.py) (symbolic identities and exact rationals: the BR threshold, Proposition BR2 at
$d = 1\ldots6$, the taper constant, §327's exponent against $T(d,C)$, the row, $c^{\ast\ast}$, both
degree caps, and the Hypothesis-K arithmetic) and [`chk2.py`](chk2.py) (exact integers and exact
rationals on real data: BR2's jump set and signed total, Proposition R1, and the pointwise scatter of
Theorem SS (ii)'s constant). Revision 1's are in [`../h279/CHECKS.md`](../h279/CHECKS.md) with
[`../h279/chk1.py`](../h279/chk1.py) and [`../h279/chk2.py`](../h279/chk2.py); the first version's, by
h234, are [`../h234/check.py`](../h234/check.py) and [`../h234/check2.py`](../h234/check2.py).

Primary data and code for every measured number are in the fork folders cited by section:
[`../h218`](../h218) (261), [`../h222`](../h222) (265), [`../h227`](../h227) (270),
[`../h228`](../h228) (271), [`../h229`](../h229) (272), [`../h230`](../h230) (273),
[`../h231`](../h231) (274), [`../h232`](../h232) (275), [`../h233`](../h233) (276),
[`../h241`](../h241) (284), [`../h250`](../h250) (293), [`../h251`](../h251) (294),
[`../h254`](../h254) (298), [`../h258`](../h258) (302), [`../h260`](../h260) (304),
[`../h261`](../h261) (305), [`../h262`](../h262) (306), [`../h267`](../h267) (311),
[`../h268`](../h268) (312), [`../h269`](../h269) (313), [`../h270`](../h270) (314),
[`../h271`](../h271) (315), [`../h272`](../h272) (316), [`../h273`](../h273) (317),
[`../h274`](../h274) (318), [`../h276`](../h276) (320), [`../h277`](../h277) (321),
[`../h278`](../h278) (322), [`../h280`](../h280) (324), [`../h281`](../h281) (325),
[`../h282`](../h282) (326), [`../h283`](../h283) (327), [`../h284`](../h284) (328),
[`../h285`](../h285) (329), [`../h287`](../h287) (331), [`../h288`](../h288) (332),
[`../h289`](../h289) (338), [`../h290`](../h290) (339), [`../h293`](../h293) (337),
[`../h294`](../h294) (342), [`../h295`](../h295) (340), [`../h296`](../h296) (341),
[`../h297`](../h297) (342), [`../h298`](../h298) (343), [`../h299`](../h299) (344),
[`../h300`](../h300) (345), and this folder [`.`](.) (348). Revisions 2 and 3 of this document are
[`../h286`](../h286) (330) and [`../h292`](../h292) (336).
