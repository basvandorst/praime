# What a polylog prime counter would have to do: the barriers, with their proofs

> **Proposed revision, not the paper.** This is a parallel draft of
> [`../../notes/PAPER_BARRIER_27DEC.md`](../../notes/PAPER_BARRIER_27DEC.md) for Bas to diff and
> adopt or reject; that file is his and was not edited. It carries the work of 27 December 2026
> (sections 277–320 of [`../../notes/GAP_25DEC.md`](../../notes/GAP_25DEC.md)), which the paper
> predates. Every claim cites the section it comes from; everything load-bearing was re-derived
> here and the results are in [`CHECKS.md`](CHECKS.md). Sections 321 and 322 landed during drafting
> and are both incorporated: 321 prices the three remaining non-enumerative routes to $\Delta$ (§7.3,
> all three fail) and 322 referees section 319's Theorem B as **minor revision** (§10).

**In short.** Counting primes or divisors below $Y$ exactly is done today in $Y^{1/3+o(1)}$ by hull
or Farey methods, and in $Y^{9/28+o(1)}$ by one published method that factors integers centred on
$Y$. Raising the degree of the local approximation from $1$ to $d$ was the natural route to
$Y^{1/(d+2)}$. Five statements close it: the piece count in the degree-$d$ model is $\gg
Y^{1/(d+2)}$, so polylog needs degree $\gg \log Y/\log\log Y$; a piece cut at Taylor error below
$1$ miscounts the floor on a fraction $1/(d+2)$ of its length; the per-piece exponent is forced to
$\ge 1/2$ by the size of the answer, which makes degree $2$ impossible and degree $3$ a knife-edge;
the sub-piece architecture cannot operate below $x = Y^{1/3}$, where the second difference of $Y/x$
reaches $1$; and the gap alphabet of the degree-$2$ near-integer set has size $\Theta(\ell)$ against
three at degree $1$, which is what Euclid exploits. The first and third of these are now
corroborated from outside the project: the published $N^{9/28}$ algorithm's curvature requirement is
**the same rational function of the degree** as our output-size table, and its own table exponent is
triangular in the degree, so two independent caps bound it (§315). On the analytic side the
random-sign null that blocks every pointwise bound is forced by $\int_0^1 B_2 = 0$, and the moment
cap behind it is sharp for every method that uses the weights only through their absolute values.

Three things are new in this revision and change the paper's shape. **The self-similarity face is a
theorem** (Theorem SS, §314), with the taper in the statement: the exceptional set of an
$M$-truncated method is the shell of a longer window with half-length $x/M$ *at* $x$, the fixed point
sits at window length exactly $Y^{1/4}/\sqrt2$, and the one escape the theorem permits is
**exactness, not finer approximation** — so *the wall is a property of rounding, not of the
hyperbola*. That sentence is the paper's thesis. **The barrier case has one hole and it is now a
single named integer**: bulk repair of the exceptional set is the signed count $\Delta$ (Theorem BR,
§316), which is not forbidden by output size, is not fast by any route tried, and has no lower bound
(§318). And **the hardness is created by the project's own rule**, not by the problem: three
independent sections now show that a method permitted to test candidates, or to be wrong, walks
under the $x^{1/3}$ wall (§§305, 306, 311).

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
| 3 | per-piece exponent $C = \max(1/2, c_L)$; table $T(d,C)$; $T(d,1) = Y^{1/2}$ | **proved** (closed form + optimiser); **its output-size justification now holds only below the balance point** | 273, **316** |
| 4 | the sub-piece architecture cannot operate below $x = Y^{1/3}$ | **proved** | 270 |
| 5 | gap alphabet $3$ at $d=1$, $\Theta(\ell)$ at $d=2$ | **measured** | 272 |
| 6 | the square condition is an exact integer identity; the sieve locator is complete | **proved + measured** | 265, 272 |
| 7 | full-period quadratic floor sums give class numbers | **classical**, verified; exponents now corroborated from the literature | 265, **313** |
| 8 | the random-sign null is forced by $\int_0^1 B_2 = 0$ | **proved** | 271, 276 |
| 9 | the moment cap $s \le 3/2$ is sharp for coefficient-blind methods | **proved** | 248, 250 |
| 10 | the reassembly identity is algebraically vacuous | **proved** | 275 |
| 11 | $w_{\rm frag} \to 1$ | **derived**; measured input now has an error bar, and the missing side of the orders is the lower one, partly proved | 276, **320** |
| **12** | **Theorem SS: the exceptional set is the tapered shell of a longer window; fixed point $Y^{1/4}/\sqrt2$** | **(i), (iii) proved; (ii) measured with derived constants** | **314** |
| **13** | **Theorem BR: above the balance point a bulk repair is the single integer $\Delta$** | **proved** | **316** |
| **14** | **Proposition R: no per-execution floor is moved by internal randomness** | **proved** | **311** |
| **15** | **Theorem S: a zero-based formula needs $T \ge (\pi/\ln2)(2N^{*}-1-D)$** | **proved** | **302** |
| **16** | **the degree is capped twice over: our output-size table and Li's table are both $\to 1/3$** | **proved (exact rationals), published corroboration** | **315** |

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

**The qualification, and it is this revision's most important correction (§316).** Proposition 3
justifies the floor $C \ge 1/2$ by calling the term $\ell/M$ *the size of the output*. Theorem BR
shows that **above the balance point this is false**: the entire contribution of the exceptional set
is one integer, so there is no output of size $\ell/M$ to emit. The floor survives as a statement
about *enumeration* — any method that resolves the points one at a time pays $|S|$ — but **not as an
information-theoretic floor**, and that distinction is where points 49 and 50 now rest (§7). The
numbers in the table are unaffected; what is withdrawn is one sentence of their justification.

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

### 6. The self-similarity of the near-divisors — now a theorem

Idea 50 asked for the fixed-point statement as a theorem. Section 293 found its claim **false as
stated** (the shell is tapered); section 314 proves the corrected form. With $r = Y\bmod x$, $t(x) =
\min(r,x-r)$, $\mathrm{ND}(Y,M) = \{x\le A: M\,t(x)<x\}$ and $\mathrm{Shell}(Y,H) = \{x\le A: t(x)\le
H\}$:

**Theorem SS (section 314).**

**(i) Tapered shell identity (proved, unconditional).** $x\in\mathrm{ND}(Y,M)$ **iff** $x \mid N$ for
some $N$ with $|N-Y| < x/M$. *Proof.* The multiples of $x$ nearest $Y$ lie at distances $r$ and
$x-r$, so $\min_{x\mid N}|N-Y| = t(x)$, and $M\,t(x)<x \iff t(x)<x/M$. $\square$ Hence the
exceptional set is the shell whose half-length **at $x$** is $x/M$, growing linearly in $x$ — not the
uniform shell of half-length $\sqrt Y/M$. ($0$ failures of $2\,879\,964$ in three implementations;
$0$ of $13\,032\,582$ held out.)

**(ii) The two densities (derived constants, measured).** $\mathrm{ND}$ has local density $2/M$,
**constant in $x$**; the shell has $2H/x$, falling like $1/x$. At the idea's uniform window $H = A/M$,

$$\frac{\mathbb E|\mathrm{Shell}(Y,A/M)|}{\mathbb E|\mathrm{ND}(Y,M)|} \;=\; 1+\ln\frac M2 \quad\textbf{exactly},$$

which is section 293's measured overcount, derived rather than fitted (symbolic derivation reproduced
in `CHECKS.md`). **That is the taper, quantified:** the rectangular reading is right only at the top
of the band and overcounts by a logarithm below it.

**(iii) Resolution–window duality and the fixed point (proved).** $M\cdot H = \sqrt Y$ exactly, with
$H = 1$ at $M = A$, where the set collapses to the divisors of $Y$. Resolving a window of length $h$
requires $M \ge \sqrt Y/h$.

**(iv) The two branches and the exact crossover.** In the model of §286 Prop 3, either $M \ge \sqrt
Y/h$ and the harmonic term alone is $\ge\sqrt Y/h$, or the unresolved set is the tapered shell of a
window of half-length $\sqrt Y/M > h$ — *a problem of the same shape on a longer window*. Their
balance is $\min_M[M+2A/M] = 2\sqrt2\,Y^{1/4}$ at $M^{\ast} = \sqrt2\,Y^{1/4}$ (Theorem ND3), so in
**window** coordinates the fixed point is

$$H^{\ast} \;=\; \frac{A}{M^{\ast}} \;=\; \frac{Y^{1/4}}{\sqrt2},$$

exactly $1/\sqrt2$ times the degree-$1$ Farey cell $\ell_1 = Y^{1/4}$ — **so the
Coppersmith–Howgrave-Graham lattice range sits precisely at the self-similar point**. Measured on the
full integer $M$-grid at $1.0183$ and $1.0021$ times $Y^{1/4}/\sqrt2$ ($24$ random $Y$ each), held out
at $0.9875$. (All four displayed identities re-derived symbolically in `CHECKS.md`.)

**(v) Necessity, not reduction.** Inside the approximate-and-round model the step is a necessity —
parity at resolution $1/M$ requires resolving every element of $\mathrm{ND}(Y,M)$ at $\ge1$ unit each
— direction *parity $\Rightarrow$ shell*. The converse (a shell oracle giving window parity in polylog
extra) is **not** established, so this is **not a reduction between problems**; outside the model it
is an analogy of shape only. Section 293 was bitten by exactly this distinction on idea 26's claim
(a), and the same care is owed here.

**What it forbids:** within the model, any recursion whose window length is non-decreasing — each
branch-1 step walks *away* from its base case. **What it permits, and only this: exactness, not finer
approximation.** $\mathrm{ND}(Y,M)$ is *defined* by the rounding tolerance; an exact primitive has no
tolerance and no exceptional set, so the recursion never starts. **The wall is a property of
rounding, not of the hyperbola** — and the degree-$d$ ladder is the only architecture that takes that
escape, priced at a class number at $d = 2$.

**The bite is asymptotic, and this was a registered clause that failed.** At $h = \ln^2Y$ the branch-2
cost $\sqrt Y/h$ exceeds the project's own $Y^{1/3}$ baseline only from $Y\approx10^{20}$: the ratio
runs $0.0635, 0.0875, 0.1310, 0.1638, 0.3420, 1.0159$ at $Y = 10^8,10^{10},10^{12},10^{13},
10^{16},10^{20}$. At every scale this project computes at, the "forbidden" branch is **cheaper** than
the baseline. The same crossover appears in section 298's own failed clause, and it belongs in the
statement.

**Honest limit of the analogy.** Idea 50's last sentence — that the near-divisors are the "primes" of
the lattice problem and their distribution the same question one level down — is **an analogy, not a
theorem**: near-divisor gaps are those of a Poisson process of **constant** intensity $2/M$ (mean gap
$M/2$ to $0.6$ % held out), whereas the primes have intensity $1/\ln x$. With no logarithmic
thinning, the gap-*growth* question that defines the prime problem does not arise one level down,
which is exactly where the analogy would have had to hold.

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

**So for $M \ge 4\sqrt\ell$ the whole bulk repair is the single integer $\Delta$**: $|E|<\tfrac12$ in
$\mathbf{100\,\%}$ of $127$ (piece, $M$) pairs at $10^8$, $10^{10}$ and a random $Y$, median $|E| =
0.0068, 0.0024, 0.0024$ and $0.00023$ held out; the identity itself $0$ failures of $352$ and $0$ of
$24$ held out. Re-verified independently here on $12$ pieces at three $Y$ in exact rationals: **0
failures, max $|E| = 0.082$** (`CHECKS.md`).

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
reaches at most one Farey cell" is the same statement in cell coordinates.

**7.3 The hole: computing $\Delta$ (section 318).** The survivor is an identity for the total, and
here the paper must be exact about what is and is not known.

- **The only exact linearisation is strictly worse than enumeration, and priced.** Linearising
  $\gamma t^2$ to tolerance $1/M$ needs $N_{\rm sub} = 2\gamma\ell^2M$ sub-pieces, which with
  $\gamma\ell^3 = x_0$ at the operating point $M = 4\sqrt\ell$ is

  $$\frac{N_{\rm sub}}{\ell} \;=\; \frac{2Mx_0}{\ell^2} \;=\; \frac{8\sqrt Y}{x_0} \;\ge\; 8,$$

  **with equality exactly at the band top** $x_0 = \sqrt Y$ and growing as the piece moves down the
  band (measured medians $17.1$–$17.3$, minimum $8.0$; held out median $24.2$, law to $3.2$ %;
  reproduced here to $0.2$ %, `CHECKS.md`).
- **No exact splitting exists (proved).** Translation preserves the quadratic coefficient, so an exact
  reduction needs $Ys^2\bmod D$ linear in $s$, and the longest arithmetic-progression prefix of
  $Ys^2\bmod D$ is **exactly $2$ in $24$ of $24$ pieces** — the trivial length. With §287's involution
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

| route | what binds it | margin |
|---|---|---|
| Gauss-sum completion | the frequency count is $\Theta(\ell)$, **not** $\mathrm{polylog}$ | ties enumeration read generously; $\ell\cdot\mathrm{polylog}$ or $\ell^2$ read honestly |
| CHG lattices on the short-interval congruence | $D/M$ targets, and the form is rank $1$ | dead twice over |
| $\varepsilon$-accurate engine $+$ exact correction | accuracy is free, the correction **count** is everything | circular |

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

**Consequence, stated plainly.** Points 49 and 50 rest on one gap: *a non-enumerative exact evaluation
of a quadratic-congruence count in a short interval*. The owed clause of sections 286 and 293 does not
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
| output size $\ge\ell^{1/2}$ (§286.4) | information / output size | **yes** | yes |
| near-divisor $\Theta(\sqrt\ell)$ (§288.3) | per-execution charge | **yes** | no |
| Theorem S (§302) | constraint on the *representation* | **yes**, per realisation | yes |
| §284 Prop 1 | what a coefficient-blind *estimate* can prove | not a cost floor | — |
| Corollary G (§104) | **upper** bound, hull-walk cost law | not a lower bound | — |

Two entries correct the paper's own habit of calling everything a floor: §284's Proposition 1 is a
statement about estimates, and Corollary G is an upper bound. **Yao's minimax is redundant, not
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
which solve successively and uniquely because $\operatorname{char}\ne2$. Characteristic $2$ degenerates
totally ($A_n = 2b_1 \equiv 0$, so $\theta$ loses $b_n$ entirely). Section 322 refereed it with an
independent implementation and returned **minor revision**: the mathematics is correct, prime powers
included, with two auxiliary defects of record and the bridge from the proved statement back to §239's
measured one asserted rather than proved.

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
| Proposition 3 | that the answer can be produced without enumerating it — but note §7.1: above the balance point the output is **one integer**, so what remains is an enumeration floor, not an information floor |
| Proposition 4 | that the method works scale by scale; the pinning $x\,A_2^{1/3} = Y^{1/3}$ is exact at every scale |
| Propositions 5, 6 | that the near-integer set is described by a finite gap alphabet; at degree $2$ it has $\Theta(\ell)$ gaps and the complete locators cost $\ge\ell$ |
| Proposition 7 | nothing to break: a polylog full-period primitive would solve a recognised hard problem (point 50) |
| Proposition 8 | that second moments suffice; the null is forced, so only a sign statement can help |
| Proposition 9 | that the weights enter through their absolute values; and by §284 the saving must sit in the $k$-sum, the $j$-sum being worth at most $1.42$ |
| Proposition 10 | that a sub-population can carry the proof; a cut helps only in proportion to its weight |
| **Proposition 11** | that raising the degree helps at all: our output-size cap and Li's table cap both return to $1/3$, from the primal and dual sides |
| **Theorem SS** | that sharpening the approximation can work; the exceptional set is self-similar and only an **exact** primitive escapes it |
| **Theorem BR** | **nothing yet** — this is the hole. A non-enumerative exact evaluation of $\Delta$ would break the whole case; four routes are priced and all fail (§§318, 321), and no bound forbids a fifth |
| **Proposition R** | that internal randomness can help; it cannot move a charge indexed by the input |
| **Theorem S** | that the analytic side can be truncated; $T \gg X/\log^2X$ for any usable resolution, decisions included |

The two candidates left that are *not* coefficient-blind are the window parity of point 49 and the
rank-two input; the heavy tail behind section 259's objection (p99 $= 46$–$155$, driven by $\mid
S_{\rm tot}\mid \approx 0$) is where a pointwise break would have to come from.

## The limits of this paper

A barrier paper should be explicit about the reach of each of its own statements.

**Unconditional, outside any model of ours:** Theorem SS (i) and (iii) — the tapered shell identity
and $M\cdot H = \sqrt Y$; Theorem S; Proposition R; Theorem BR (i); Proposition 9's focusing
construction; Proposition 8's null; Proposition 10's identity; Proposition 7 (classical); Proposition
11's exponent identity (exact rationals).

**Model-internal — all inside §286 Proposition 3, which charges $\ge1$ per harmonic and $\ge1$ per
undecidable point:** Theorem ND3's $2\sqrt2\,Y^{1/4}$; the per-piece $\Theta(\sqrt\ell)$ of §288;
Theorem SS (iv) and its forbidding clause; Propositions 1 and 3's cost tables. **These are the
statements the hole of §7.3 touches**, since the charge they share is exactly what a non-enumerative
$\Delta$ would evade. They are also Las-Vegas-proof but not Monte-Carlo-proof (§8).

**Measured, with no proof:** the square-root cancellation law $|B_{\rm frag}| \asymp c_f\sqrt\ell$
($c_f = 0.353, 0.361$) — which is precisely the gap between $\Omega$ and $\Theta$ in §5.4, so the
fragment orders are conditional on one measured law rather than open; the constants in Theorem SS (ii),
which are equidistribution heuristics with derived (not proved) constants — the $O(\ln M)$ and the
$1+\ln(M/2)$ rest on $t(x)/x$ behaving uniformly, which is itself what Theorem N is about; the bulk
decay exponent $-0.5176\pm0.0596$; the gap alphabet of Proposition 5; the harmonic count's linearity
(§317), where the honest quotation is "exponent $1$ within error" plus a tail level.

**Recall, still not read at the source:** Coppersmith 1996 and Howgrave-Graham 1997 (the $N^{1/4}$
divisors-in-intervals range, corroborated twice from secondary sources); Shanks 1969 and
Hafner–McCurley 1989 (the class-number exponents, likewise); Bernstein's inequality and counting SETH
as used in §§302 and 307; Li's Sections 3, 6 and Lemma 10's proof. **No longer recall:** Li's method,
statement and AI disclosure, and Hiary's Theorem 1.1, both read at the source (§§313, 315).

**Section 321's routes are priced but not excluded**: each of the four is shown to cost $\ge|S|$, which
is a statement about those four constructions, not about every method.

**Two things a reader should not take from this paper.** First, that the barriers are about the
difficulty of counting primes: they are about counting primes *without testing candidates and without
error* (§0), and three sections now show the wall moves when either clause is relaxed. Second, that
the case for points 49 and 50 is complete: it has exactly one hole, named in §7.3, and that hole is
where a polylog method would have to come through.

## Validation

Independent re-derivations for this revision are listed with their results in
[`CHECKS.md`](CHECKS.md); the scripts are [`chk1.py`](chk1.py) (exact rationals and symbolic
identities) and [`chk2.py`](chk2.py) (Theorem BR, the linearisation price and the residue congruence
on real pieces). Earlier re-derivations by h234 for the first version are
[`../h234/check.py`](../h234/check.py) and [`../h234/check2.py`](../h234/check2.py).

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
[`../h278`](../h278) (322).
