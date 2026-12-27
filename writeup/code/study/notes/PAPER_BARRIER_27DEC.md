# What a polylog prime counter would have to do: the barriers, with their proofs

**In short.** Counting primes or divisors below $Y$ exactly is done today in $Y^{1/3+o(1)}$ by hull or Farey methods, and in $Y^{9/28+o(1)}$ by one method that factors integers near $Y$. Raising the degree of the local approximation from $1$ to $d$ was the natural route to $Y^{1/(d+2)}$. Five statements close it: the piece count in the degree-$d$ model is $\gg Y^{1/(d+2)}$, so polylog needs degree $\gg \log Y/\log\log Y$; a piece cut at Taylor error below $1$ miscounts the floor on a fraction $1/(d+2)$ of its length; the per-piece exponent is forced to $\ge 1/2$ by the size of the answer, which makes degree $2$ impossible and degree $3$ a knife-edge; the sub-piece architecture cannot operate below $x = Y^{1/3}$, where the second difference of $Y/x$ reaches $1$; and the gap alphabet of the degree-$2$ near-integer set has size $\Theta(\ell)$ against three at degree $1$, which is what Euclid exploits. With the only complete locators in hand the whole ladder collapses to $Y^{1/2}$ at every degree. On the analytic side the random-sign null that blocks every pointwise bound is forced by $\int_0^1 B_2 = 0$, and the moment cap behind it is sharp for every method that uses the weights only through their absolute values.

## The question

Two targets are open in this project's scale (sections 1–246 of [GAP_25DEC.md](GAP_25DEC.md)).

**(49)** A procedure for the parity of the primes in a short window costing less than $Y^{1/3}$, or a lower bound of $Y^{1/3}$ in a uniform integer model with floor.

**(50)** The same in time polynomial in $\log Y$.

Both were pursued through the *degree ladder*: approximate $Y/x$ on a piece by a Taylor polynomial of degree $d$, sum the floors of the polynomial by a fast primitive, and correct the few places where the polynomial and the hyperbola disagree. Idea 17 of [IDEAS_50_26DEC.md](IDEAS_50_26DEC.md) predicted cost $Y^{1/(d+2)}$, with $d = 1$ the known wall $Y^{1/3}$ and $d \to \infty$ polylog.

This note assembles what 26 December 2026 established about why that does not work, and what the analytic side of the companion problem (the vertex count at *every* $Y$, point 48) runs into. It is a barrier paper: its value is that each statement is either proved or labelled with the status it actually has. Nothing here is a new algorithm. The companion manuscript [PAPER_HULL_26DEC.md](PAPER_HULL_26DEC.md) proves the positive results on the vertex count and is not repeated.

Notation follows the companion: $\gamma_x = Y/x^3$, $\alpha_x = \{Y/x\}$, $\beta'_x = \{Y/x^2\}$, $K_0 \asymp Y^{1/6}$ the Farey cell scale, $\mu(Y) = c'Y^{1/3}\ln(A/z)$ with $c' = 2^{4/3}I/\pi^2 = 0.692543\ldots$, and $\psi(u) = \{u\} - 1/2$. A *piece* is a maximal interval of integers carrying one polynomial; $\ell$ is its length, $M$ the number of harmonics used, $\ell_d(x) = (x^{d+2}/Y)^{1/(d+1)}$.

## What is proved

| # | statement | status | section |
|---|---|---|---|
| 1 | degree-$d$ piece count $\ge Y^{1/(d+2)}/(W_d+1)$ | **proved** | 261 |
| 2 | a piece at Taylor error $<1$ miscounts the floor on a fraction $1/(d+2)$ | **derived + measured** | 272, 273 |
| 3 | per-piece exponent $C = \max(1/2, c_L)$; table $T(d,C)$; $T(d,1) = Y^{1/2}$ | **proved** (closed form + optimiser) | 273 |
| 4 | the sub-piece architecture cannot operate below $x = Y^{1/3}$ | **proved** | 270 |
| 5 | gap alphabet $3$ at $d=1$, $\Theta(\ell)$ at $d=2$ | **measured** | 272 |
| 6 | the square condition is an exact integer identity; the sieve locator is complete | **proved + measured** | 265, 272 |
| 7 | full-period quadratic floor sums give class numbers | **classical**, verified | 265 |
| 8 | the random-sign null is forced by $\int_0^1 B_2 = 0$ | **proved** | 271, 276 |
| 9 | the moment cap $s \le 3/2$ is sharp for coefficient-blind methods | **proved** | 248, 250 |
| 10 | the reassembly identity is algebraically vacuous | **proved** | 275 |
| 11 | $w_{\rm frag} \to 1$ | **derived**, one measured input, direction not proved | 276 |

## The math

### 1. The three faces of the obstruction

Exact counting below $Y$ has to deliver three things at once: the *size* of the sum, the *exactness* of each floor, and a statement at *every* $Y$ rather than almost every $Y$. Each face has its own barrier below: exactness is faces 2 and 6, size is face 3, every-$Y$ is faces 8–10. The useful lesson of the day is that these are independent — the size has been available all along (§5.4), and what is missing is exactness cheaply and pointwise control.

### 2. The degree ladder, closed

**Proposition 1 (model lower bound; proved, section 261).** Let $\mathcal M_d$ be the model on $(z, A]$, $A = \lfloor\sqrt Y\rfloor$, in which the integers are partitioned into consecutive pieces, each carrying one real polynomial $P_i$ of degree $\le d$ with $\lfloor P_i(t)\rfloor = \lfloor Y/t\rfloor$ at every integer of the piece, at cost one unit per piece plus $z$ for direct evaluation below $z$, the primitive $\sum_{t\in I}\lfloor P\rfloor$ being free. Then for $Y > Y_d = (C_d^{d+1}2^{d+2})^2$,

$$E + z \;\ge\; \frac{Y^{1/(d+2)}}{W_d+1},\qquad W_d = \max(2d+3,\,4C_d+1),$$

$$C_d = \left(\frac{(4(d+1))^{d+1}}{(d+1)!}\right)^{1/(d+1)} = 5.656854,\ 6.603854,\ 7.228816,\ \nearrow 4e = 10.873127 .$$

The engine is the exact divided difference of $f(t) = Y/t$,

$$f[t_0,\dots,t_{d+1}] = \frac{(-1)^{d+1}Y}{t_0t_1\cdots t_{d+1}},$$

verified symbolically here for $d = 1,\dots,4$ (`check.py`) and in section 261 for $d \le 6$ with exact rational arithmetic. Boundedness of $C_d$ in $d$ keeps the constant polynomial in $d$, which is what makes the corollary bite: a method in $\mathcal M_d$ running in $\log^cY$ forces $d \gg \ln Y/((1+c)\ln\ln Y)$. **Approximation alone cannot reach polylog; it needs the arithmetic of $Y$.** Upper and lower bounds agree in the exponent for every $d$, constants apart by $\asymp 2d$.

What Proposition 1 does **not** say: it bounds a piece count, never a running time, since the primitive is free in $\mathcal M_d$; and $\mathcal M_d$ is not the uniform integer model with floor that point 49 asks for. It earns no point.

**Proposition 2 (the piece definition; derived and measured, sections 272, 273).** If a piece is cut where the Taylor error first reaches $1$ — the definition used throughout sections 261–270 — then $\lfloor P(t)\rfloor \ne \lfloor Y/(x_0+t)\rfloor$ whenever the error straddles an integer. With error $\asymp (t/\ell)^{d+1}$ the expected mismatch fraction is

$$\int_0^1 u^{d+1}\,\mathrm{d}u = \frac{1}{d+2},$$

measured $0.266, 0.247, 0.247, 0.249$ at $d = 2$ against $0.250$ and $0.195, 0.197$ at $d = 3$ against $0.200$ (section 272), reproduced independently with a held-out $d = 4$ at ratios $0.930, 0.919$ (section 273). Such a piece therefore carries $\Theta(\ell)$ floor mismatches — a correction set larger than both the $M$ harmonics and the $2\ell/M$ near-integer points — which forces the per-piece cost exponent to $1$ on its own. **Every cost computed in sections 261–270 was computed for pieces that do not reproduce the floor.** Cutting at error $<1/M$ instead gives $\ell = (x_0^{d+2}/(MY))^{1/(d+1)}$ and makes the two correction sets the same order.

**Proposition 3 (the output floor and the corrected table; proved, section 273).** With the piece definition of Proposition 2 the architecture pays $M$ harmonics, $\Theta(\ell/M)$ near-integer corrections, $\Theta(\ell/M)$ floor mismatches and a location cost $\ell^{c_L}$. Since $M + \ell/M \ge 2\sqrt\ell$ with equality at $M = \sqrt\ell$, and the term $\ell/M$ is the *size of the output*,

$$C = \max(1/2,\ c_L)$$

is not a free parameter. The block exponent is top-dominated ($\partial E/\partial\theta > 0$ for every $C > 0$), so the cut never binds and the total is

$$T(d,C) = Y^{\frac{2-C+Cd}{2(d+2-C)}},\qquad T(d,\tfrac12) = Y^{\frac{d+3}{2(2d+3)}} .$$

| $d$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | $\infty$ |
|---|---|---|---|---|---|---|---|---|---|
| total at $C = 1/2$ | $2/5$ | $5/14$ | $1/3$ | $7/22$ | $4/13$ | $3/10$ | $5/17$ | $11/38$ | $1/4$ |
| $c^{\ast\ast}(d) = \frac{2(d-1)}{3d-1}$ | $0$ | $2/5$ | $1/2$ | $6/11$ | $4/7$ | $10/17$ | $3/5$ | $14/23$ | $2/3$ |

Beating $Y^{1/3}$ needs $C < c^{\ast\ast}(d)$. Against the floor $C \ge 1/2$: **degree $2$ is impossible** (it would need $C < 2/5$), **degree $3$ is an exact knife-edge**, **degree $4$ is the first feasible degree**, with slack $1/22$. An independent grid optimiser over three variables, using no closed form, agrees with the table to $5.6\cdot10^{-17}$ at all eight degrees; the same framework fed the old error-$<1$ pieces returns sections 270's and 272's exponents exactly, so the entire difference between the four successive accountings is the piece definition. All entries of both rows, and $T(d,1) = 1/2$, re-derived here in `check.py`.

**The decisive row.** With the only *complete* locators available — the scan and the wraps, both $c_L = 1$ (Proposition 6) — the grid returns

$$T(d,1) = Y^{1/2}\quad\text{for every } d .$$

The ladder does not merely fail to beat $Y^{1/3}$: it collapses to direct evaluation of the whole band at every degree.

The $d = 1$ entry reads $2/5$ because the table prices degree $1$ *inside this architecture*. The classical $Y^{1/3}$ algorithms are outside it: on a Farey cell the lattice points under the hyperbola and under the tangent coincide exactly, with no Taylor error, no correction set and no harmonics. That is why the harmonic architecture must climb to degree $4$ merely to beat a benchmark set from outside it.

**Proposition 4 (the domain barrier; proved, section 270).** Let $A_2 = Y/x^3$ be the second-derivative scale, the same for every outer degree. The sub-piece method (linearise on $\ell' = (A_2M)^{-1/2}$, then run Euclid) has $\ell' \le A_2^{-1/2}$, so

$$\ell' \ge 1 \iff x \ge Y^{1/3},$$

and where it operates,

$$(\text{pieces at the scale})\times(\text{per-piece cost}) = x\,A_2^{1/3} = Y^{1/3}$$

**identically in $d$ and in $x$** — verified symbolically here. Hence the band total is $\asymp Y^{1/3}\log Y$ for every $d \ge 2$ and *every batch strength, a free batch included*; the corrected optimiser returns $1/3$ at $d = 2,3,4,6,10,20$ for every batch exponent. $Y^{1/3}$ is the scale at which the second difference of $Y/x$ reaches $1$, which is also where the degree-$1$ Farey cell reaches length $1$: the architecture is pinned by its domain, not by its cost.

Two subsidiary facts kill the batch idea at its premise (section 270). Consecutive sub-piece slopes do form an arithmetic progression, $\alpha_i = B + i\delta$ with $\delta = 2A\ell'$ (exact, $0$ failures on $1600$ sub-pieces), but at the optimal $M$ one has $\ell'/\delta^{-1/2} = \sqrt2$ exactly, so the sharing ceiling falls short of the required depth by that factor — and the realised sharing is far below the ceiling, the median number of shared leading partial quotients being $1$. Continued fractions are not continuous in the slope. And merging $w$ sub-pieces leaves residual $A(w\ell')^2 = w^2/M$, independent of $w$: merging $w$ of them is taking one sub-piece $w$ times too long, so no hierarchical emptiness certificate is admissible.

### 3. Locating the near-integer points

**Proposition 5 (the gap alphabet; measured, section 272).** On one piece and one modulus, counting distinct integer gap lengths of the sorted residues: the **linear** Taylor part has $3$ (the three-distance theorem; $2$ at degeneracies), the **quadratic** part has $\Theta(N)$ — ratios $0.989$–$1.000$ with growth slope $\mathrm{d}\log(\#\text{gaps})/\mathrm{d}\log N = 0.9998$ over $N = 64$–$32768$. Three-distance is exactly what Euclid exploits at degree $1$: at most three gap lengths make the near-integer points three explicit arithmetic progressions. At degree $2$ every gap is distinct, so no finite gap alphabet and no analogous description exists. *49's barrier in one line: the degree-$2$ near-integer set must be described in fewer than $\ell$ operations, and its gap alphabet has size $\Theta(\ell)$.*

**Proposition 6 (the square condition and the complete locator; proved and measured, sections 265, 272).** With $s = 2At+B$ and $D = B^2-4AC$,

$$s^2 - D \;\equiv\; 4A\bigl((At^2+Bt+C) \bmod q\bigr) \pmod{4Aq},$$

an exact integer identity ($4800$ of $4800$ in section 265, re-verified independently on $3907$ cases in section 272). Locating the near-integer points of a degree-$2$ piece is therefore: *find $s$ in a short arithmetic progression with $s^2 \bmod 4Aq$ in a short interval* — the quadratic sieve's search. Enumerating the quotient with one integer square root and one step of the progression is a **complete** locator: $0$ misses and $0$ false positives against integer brute force at six scales. Its cost is the number of wraps, $U = \ell Y/x_0^2 \ge \ell$ on the whole band, with equality only at $x_0 = \sqrt Y$. So the two complete enumerations available — the scan and the wraps — are both $\ge \ell$, and neither is sublinear.

Three attacks on that search are excluded at their premises (section 272): lattice reduction, because the short-interval determinant condition gives $N^2 \lesssim M$ while solutions exist only for $M \lesssim N$, so it bites exactly where there is nothing to find; class-group arithmetic, twice over, since the condition $s^2 - 4Aqu \in I$ is **linear in $u$**, a congruence and not a binary quadratic form, and a ladder piece covers a fraction $\ell/x_0^3 \in [5\cdot10^{-17}, 5\cdot10^{-9}]$ of a period where the class-number identity needs a complete one; and CRT meet-in-the-middle, because an interval is not a product set in CRT coordinates and the cross term blocks baby-step giant-step.

One caution recorded with the data (section 272): the located set and the genuine near-divisors $\{t : \|Y/(x_0+t)\| < 1/M\}$ agree in *count* to $3$ % but overlap in only $0.42$–$0.58$ of their elements, Jaccard falling $0.42 \to 0.27$. The equivalence is of shape and size, not of instance; "the locator enumerates the near-divisors" would be a false claim.

### 4. Class numbers: a barrier for point 50 (classical)

**Proposition 7 (classical; verified, section 265).** For $p \equiv 3 \pmod 4$, $p > 3$, and every $a$ coprime to $p$, writing $S(a,p) = \sum_{t<p}\lfloor at^2/p\rfloor$ and $\chi$ the Legendre symbol,

$$h(-p) \;=\; \chi(a)\Bigl[\,S(a,p) - \frac{a(p-1)(2p-1)}{6} + \frac{p-1}{2}\,\Bigr].$$

This is Dirichlet's class number formula in elementary dress and should be assumed known. Section 265 verified it on $1538$ pairs with zero failures, with $h$ computed two independent ways and re-checked against PARI; it is re-verified here on $156$ further pairs with zero failures (`check2.py`), recovering for instance $h(-1999) = 27$ from one floor sum and one Legendre symbol. On the complementary class the sum degenerates: for $p \equiv 1 \pmod 4$, $S(a,p) = a(p-1)(2p-1)/6 - (p-1)/2$ exactly.

Consequence: **a polylog full-period quadratic floor sum would give polylog class numbers**, where the best known are $p^{1/4+\varepsilon}$, $p^{1/5+\varepsilon}$ under GRH, and subexponential methods — all *recall* here, unverified from a source in this repository. This is a named barrier for point **50**. It is *not* a barrier for point 49, because no full period fits inside a ladder piece (section 265, and Proposition 6 from the other side).

### 5. The every-$Y$ side

#### 5.1 The null is forced

**Proposition 8 (proved; sections 271, 276).** For a fragment of length $\ell$ with step $\theta$ and offset $c$, writing $B = \sum_{h<\ell}\psi(c+h\theta)$:

$$E_c[B] = 0 \text{ termwise},\qquad E_c[B^2] = \frac{\ell}{12}\Bigl[1 + 2\sum_{d<\ell}\bigl(1-\tfrac{d}{\ell}\bigr)6B_2(\{d\theta\})\Bigr],$$

and since $\{d\theta\}$ is equidistributed for each fixed $d \ge 1$ while $\int_0^1 B_2 = 0$,

$$\int_0^1 E_c[B^2]\,\mathrm{d}\theta = \frac{\ell}{12}\quad\text{exactly, for every }\ell .$$

Equivalently, in closed form (section 276),

$$E_c[B^2] = \frac{1}{2\pi^2}\sum_{m\ge1}\frac{1}{m^2}\Bigl|\frac{\sin\pi\ell m\theta}{\sin\pi m\theta}\Bigr|^2 ,$$

whose $\theta$-average is $\ell\,\zeta(2)/(2\pi^2) = \ell/12$. Both forms are re-verified here (`check.py`, `check2.py`: the bracket's $\theta$-average is exactly $1$ at $\ell = 5, 10$; $\zeta(2)/(2\pi^2) = 1/12$), and section 271 confirms the first numerically to $7\cdot10^{-8}$.

**So the random-sign null measured in sections 248, 259 and 264 is an identity, not a coincidence**: the coherent class ($6B_2 \to +1$) and the anticoherent classes ($-1/2$, $-1/3$) compensate exactly on average over $\theta$. The individual fragments are strongly coherent and increasingly so — pooled $\sum B^2/\sum(\ell/12) = 1.626, 2.099, 2.582, 3.102$ over $10^8$–$10^{13}$ — while their $\theta$-average stays at the independent-signs value. **It fixes the second moment only and says nothing about signs**, which is precisely where an every-$Y$ statement lives.

#### 5.2 The coefficient-blind cap

**Proposition 9 (focusing; proved, section 250).** For any real frequency set of size $N$ with spread $\Lambda$ and any window with $|W| \ge 1/\Lambda$, the coefficients $a_\theta = e(-\nu_\theta u_0)$ give $|S(u_0)| = N$ and $\mathrm{Re}\,S \ge N/2$ on $|u-u_0| \le 1/(6\Lambda)$, hence

$$\frac{1}{|W|}\int_W|S|^p \;\ge\; \frac{N^p}{2^p\,3\Lambda|W|} .$$

A mean value that uses the weights only through $|w_\theta|$ can therefore hold only for $p \le p^{\ast} = 2\ln(\Lambda|W|)/\ln N \to 3$, and at $p = 6$ it fails by $N^3/(\Lambda|W|) = Y^{1/2}/\Lambda$. **So section 248's threshold $s \le 3/2$ and its $Y^{1/2}$ sixth-moment deficit are sharp for every coefficient-blind method, not artefacts of the triangle inequality.** Measured: the crossover sits at $p = 3.318$ against the predicted $p^{\ast} = 3.474$, and the near-energy excess of section 248 is exactly $1/9$ of this floor — $9\times75.00 = 675.03$ to the last digit, two languages for one quantity.

In this frame the Farey system is one-dimensional with no curvature, so decoupling and efficient congruencing do not apply *by hypothesis* rather than by loss of constants; and the exact energies $E_2(0) = 0.998\cdot2N^2$, $E_3(0) = 0.994\cdot6N^3$ say the frequencies carry no rigidity a count could use.

The scale $K_0 \asymp Y^{1/6}$ recurs as the price in several independent coordinates — the $R$-direction of the cell weights (section 234), the moment ladder after its one available dispersion gain (248), and the forced spectral parameter of a Kuznetsov route (254). The variance-identity form of this coincidence claimed in section 251 was **retired** by section 253 and is not counted here (§6).

#### 5.3 Decompositions cannot be the mechanism

**Proposition 10 (Theorem C; proved, section 275).** With $S_A = \sum_{r\in A}B_r$, $Q_A = \sum_{r\in A}B_r^2$, $T_A^2 = \sum_YS_A^2/\sum_YQ_A$ (null $=1$), $w_A = \sum_YQ_A/\sum_YQ$ and $P = \sum_YS_AS_{A^c}/\sum_YQ$, every partition satisfies

$$w_A(T_A^2-1) + w_{A^c}(T_{A^c}^2-1) + 2P = T^2-1 ,$$

from $S = S_A+S_{A^c}$ and $Q = Q_A+Q_{A^c}$ alone (residual $0$ symbolically, re-verified here; $4.4\cdot10^{-16}$ at five cuts and three scales in section 275). The conjecture "no cut can expose cancellation the whole does not show" is therefore **true and vacuous**: it constrains the triple, never a member, and says nothing about the sign of $P$. What it does forbid is *inferring* a bound on the whole from a sub-population.

Empirically the compensation sits in the weights, not in a cut-induced covariance: for the fragment/bulk cut $|2P|$ is $0.006, 0.147, 0.286$ of the deficit, so the fragment sub-null is a **genuine internal property of that population**, unusable because the population carries about one sixth of $\sum B^2$ (section 275, correcting section 274). Control cuts — hash, parity, phase — sit exactly where the derivation says a random half must, at $1+\tfrac12(T^2-1)$.

#### 5.4 Size was never the obstruction

Over $10^{10}$–$10^{13}$ the realised narrow sum satisfies $\mathrm{rms}(S)/\mu \approx Y^{-0.14}$ ($0.0297, 0.0180, 0.0122$, three independent data sets; sections 274, 276). **The sum is already a power below the main term; what is missing is a pointwise statement.** The triangle-inequality bound over the contiguous-run decomposition is $\Theta(\mu)$ — no asymptotic saving and no degradation, with a held-out $10^{13}$ at $0.09379$ (section 269) — so any proof must exhibit cancellation rather than estimate magnitudes.

The elementary limit object is identified: $\Theta(Y^{1/4})$ fragments of length $\Theta(Y^{1/6})$, with $\rho = \ell/k < 1$ proved for every fragment ($0$ of $238$ and $0$ of $984$). Their weight tends to $1$:

$$\frac{1-w_{\rm frag}}{w_{\rm frag}} = \frac{Q_{\rm bulk}}{Q_{\rm frag}} \asymp Y^{-1/6}$$

(section 276; $Y^{-1/4}$ under the full Raabe collapse). **Status: derived, with one measured input** — the bulk bracket decays as $k_b^{-1/2}$, flat to $2.2$ %, for which there is no derivation — **and the direction needs two-sided orders** for $N_{\rm frag}$ and $\ell_{\rm frag}$, where section 269 proves only the caps. Held out at $10^{11}$: $w_{\rm frag} = 0.1329 \pm 0.0055$ against a registered $0.13 \pm 0.035$.

Even granting it, by Proposition 10 the yield is $|C_{\rm nar}| = o(\sqrt{\sum_rB_r^2})$ **in mean square over $Y$**, which gives all but $o(1)$ of $Y$ — what the companion already has. The pointwise upgrade still needs a moment of order $2s \ge 6$ (capped at $s \le 3/2$, Proposition 9), or a short-window increment (the admissible window keeps $\rho = 0.81$ of the variance, section 256), or a structural bound the elementary picture does not contain.

### 6. The self-similarity of the near-divisors (heuristic)

Idea 50 of [IDEAS_50_26DEC.md](IDEAS_50_26DEC.md) states that every analytic method's exceptional set is a set of near-divisors, and that near-divisors of $Y$ at tolerance $1/M$ are the band divisors of the integers within $\sqrt Y/M$ of $Y$ — the shell of a longer window, a problem of the same kind and larger size unless $M > \sqrt Y/h$, where the harmonic count makes the smooth part cost $M$. **This fixed-point statement was not proved on 26 December and is carried here as heuristic.** The one datum bearing on it is Proposition 6's Jaccard measurement: the analytic correction set and the genuine near-divisors have the same shape and size but are not the same instance, which is consistent with self-similarity of the *class* rather than of the instance. A proof would be the formal content of "the wall is the near-divisors", and would say that a polylog method must break the self-similarity by a recursion in which the window shrinks.

## Corrections

Five claims made on 26 December were retired the same day by later work in the chain. They are listed because the method is part of the result: each was caught by an independent re-derivation at a different scale or with a different *model*, never by re-checking arithmetic.

| claim | retired by | what was wrong |
|---|---|---|
| variance identity $v = c'\ln2/(2K_0^2)$ (251) | 253 | true constant $v = 0.1604\pm0.0011$, $20.5\sigma$ away; and the "match with $K_0$" was circular, since $\mu/(\sqrt2\sigma) = \sqrt{\mu/2v}$ identically |
| Erdős–Turán reduction "$R_r = o(1)$, any $R\to\infty$" (252) | 255 | the display bounds the first harmonic by the higher ones; counterexample $1+\cos2\pi\varphi$ |
| the main-term constant as new (257) | 260 | it is $c'\ln2 = 0.4800343$, already in the repository to ten digits |
| between-band cancellation (262) | 263, 275 | max $\mid$corr$\mid \le 0.24$ and off-diagonal $\pm2$–$9$ % of both signs: no covariance to cancel with |
| Theorem L, "the ladder needs only $c<1$" (266) | 268, 273 | it charged every piece the length of the *shortest* piece, where $\ell \approx 1$, which is why the exponent came out independent of $c$ |

Two further corrections are internal to this note's sources: the run law $\ell^{1/3}$ of section 264 is a two-population artefact, each population obeying $\ell^{1/2}$ (267); and the $1/\ell$ sign-bias law with its constant $0.137$ (274) **does not exist** — by Lemma S the bias is odd in the curvature and vanishes identically at $\gamma = 0$, the apparent constancy surviving only because the error bars are $\pm40$ % (275). Neither is used above.

The requirement on the per-piece exponent was misstated four times in one day (266: $c<1$; 268: $c<1/(d+2)$; 270: a batch factor $\ell^{1/4}$; 272: $c<(2d-1)/(3d)$), each time by reading a non-binding term as binding, before Proposition 3 showed it was never a free parameter at all.

## What a polylog method would have to break

| barrier | the assumption that would have to fail |
|---|---|
| Proposition 1 | that the method approximates $Y/x$ by bounded-degree polynomials at all; polylog forces degree $\gg \log Y/\log\log Y$, hence arithmetic input |
| Proposition 2 | that a piece can be cut by approximation error alone; exactness, not accuracy, sets the piece |
| Proposition 3 | that the answer can be produced without enumerating it — the floor $C \ge 1/2$ is the *output size*, so the primitive would have to emit a summary, never a list |
| Proposition 4 | that the method works scale by scale; the pinning $x\,A_2^{1/3} = Y^{1/3}$ is exact at every scale, so only a method coupling scales can escape |
| Propositions 5, 6 | that the near-integer set is described by a finite gap alphabet; at degree $2$ it has $\Theta(\ell)$ gaps and the complete locators cost $\ge\ell$ |
| Proposition 7 | nothing to break: it says a polylog full-period primitive would solve a recognised hard problem (point 50) |
| Proposition 8 | that second moments suffice; the null is forced, so only a sign statement can help |
| Proposition 9 | that the weights enter through their absolute values; the cap is sharp for every coefficient-blind method, so the break must use the weight phases |
| Proposition 10 | that a sub-population can carry the proof; a cut helps only in proportion to its weight |

The two candidates left in the chain that are *not* coefficient-blind are the window parity of point 49 and the rank-two input; the heavy tail behind section 259's objection (p99 $= 46$–$155$, driven by $\mid S_{\rm tot}\mid \approx 0$) is where a pointwise break would have to come from.

## Validation

Independent re-derivations for this note (no new measurements were taken):

- [`../gap/h234/check.py`](../gap/h234/check.py) — $T(d,1) = 1/2$; $T(d,\tfrac12) = (d+3)/(2(2d+3))$; both table rows; $c^{\ast}(d)$ and $c^{\ast\ast}(d)$ with limit $2/3$; the divided-difference identity for $d = 1,\dots,4$ in general nodes; $\int_0^1u^{d+1} = 1/(d+2)$ at $d = 2,3$; $\zeta(2)/(2\pi^2) = 1/12$; $C_1, C_2, C_3$ and $4e$.
- [`../gap/h234/check2.py`](../gap/h234/check2.py) — Theorem C as an algebraic identity (residual $0$); the $\theta$-average of Proposition 8's bracket equal to $1$ at $\ell = 5, 10$ with $\int_0^1B_2 = 0$; the class-number identity on $156$ pairs $(p,a)$, $p \equiv 3 \pmod 4$ in $[7,400)$, zero failures, with $h$ from Dirichlet's character sum.
- $x\,A_2^{1/3} = Y^{1/3}$ with $A_2 = Y/x^3$, symbolically.

Primary data and code for every measured number are in the fork folders cited by section: [`../gap/h218`](../gap/h218) (261), [`../gap/h222`](../gap/h222) (265), [`../gap/h227`](../gap/h227) (270), [`../gap/h228`](../gap/h228) (271), [`../gap/h229`](../gap/h229) (272), [`../gap/h230`](../gap/h230) (273), [`../gap/h231`](../gap/h231) (274), [`../gap/h232`](../gap/h232) (275), [`../gap/h233`](../gap/h233) (276).

Recall, not verified here (no network; `references/` holds nothing on them): Hiary's theta algorithm and its degree, the complexity of class-number algorithms, Li's $N^{9/28}$ method, and the classical status of Proposition 7's identity.
