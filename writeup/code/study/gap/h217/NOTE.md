# h217 — the main-term constant of section 257 as an integral over the space of lattices

Written 26 Dec 2026, 21:55–22:20 UTC. Sources read: [section 257](../../notes/GAP_25DEC.md)
and [`../h214/NOTE.md`](../h214/NOTE.md); [`../../notes/VERTEX_THEOREMS_25DEC.md`](../../notes/VERTEX_THEOREMS_25DEC.md)
§0; [`../../notes/GAP_25DEC.md`](../../notes/GAP_25DEC.md) sections 247–252.
Pre-registration: [`PREDICTION.txt`](PREDICTION.txt).

## 0. What this fork could and could not do

**No script was run.** Every shell call in this fork was refused by a safety check on earlier
conversation content (the refusal states it fires for the rest of the session and is not a
judgement on the action). That blocks `sha256sum`, so there is no `REGISTERED.sha256`, and it
blocks the two evaluations the directive asked for. Read-only tools still worked, so the
prior-art check was done by reading, and the mathematics below is hand-derived and
hand-checked. Every number in this note is either (i) derived in closed form here and
arithmetically checkable by hand, or (ii) quoted from a named earlier section, marked as
quoted. **Nothing here is a new measurement.**

Consequently the directive's item 3 — a theorem *certified* by two independent
computations — is **not delivered**. What is delivered is the reduction that makes the
certification a one-script job, the identification of the constant with one the repo already
knows to ten digits, and two bounds that are proved outright.

## 1. The reduction (derived; the only non-elementary input is cited)

Notation of 257 §0: for a column $x$ of the top octave $x \in (\sqrt Y/2, \sqrt Y]$,
$\gamma_x = Y/x^3$, $y_x = \gamma_x^{1/3} = Y^{1/3}/x$, $\beta'_x = \{Y/x^2\}$,
$b_x = \min_{k\ge1}(k^2\gamma_x + \|k\beta'_x\|)$, $\mu = \sum_x b_x$.

**Step 1 (257 §2, proved there, used here).** $b_x = y_x\,F(\Lambda_x)$ with
$\Lambda_{y,\beta} = \{(yk,\ y^{-1}(k\beta - m)) : k,m \in \mathbb Z\}$ (unimodular) and

$$F(\Lambda) \ =\ \min\{\xi^2 + |\zeta| \ :\ (\xi,\zeta) \in \Lambda,\ \xi > 0\}.$$

**Step 2 (exact algebra).** Since $y_x = Y^{1/3}/x$,

$$\frac{\mu(Y)}{Y^{1/3}} \ =\ \sum_{x} \frac{F(\Lambda_x)}{x}.$$

**Step 3 (the weight, and why 257 §2's density does not enter).** On the top octave
$Y/x^2$ runs from $4$ down to $1$; write $j = \lfloor Y/x^2 \rfloor \in \{1,2,3\}$ and
$u = \beta'_x$, so $x = \sqrt{Y/(j+u)}$ and

$$\frac{dx}{x} \ =\ -\frac12\,\frac{du}{j+u}, \qquad
\sum_{j=1}^{3}\int_0^1 \frac12\frac{du}{j+u} \ =\ \tfrac12\ln 4 \ =\ \ln 2 .$$

So the measure carried by the main term is $\rho_\mu(u) \propto \sum_{j=1}^3 (j+u)^{-1}$,
**not** the counting density $\rho_{\rm count}(u) \propto \sum_{j=1}^3 (j+u)^{-3/2}$ that
257 §2 derived (and that I reproduced independently in the parent session,
$D^{\ast} = 0.103554$). The Jacobian $1/x = \sqrt{(j+u)/Y}$ cancels one power of
$(j+u)^{-1/2}$ exactly. This is the reason 257 §3 found the $O(1)$ discrepancy of the
horocycle parameter "harmless" — it is not that the discrepancy is small, it is that the
main term does not see the sampling density at all: *any* weight of total mass $\ln 2$ gives
the same constant, because $F$ equidistributes independently of $x$ across the octave.

**Step 4 (equidistribution; cited + derived).** For fixed small $y$, $\{\Lambda_{y,\beta} :
\beta \in [0,1)\}$ is a closed horocycle of length $\asymp y^{-1}$, which equidistributes in
$X_2 = \mathrm{SL}(2,\mathbb Z)\backslash\mathrm{SL}(2,\mathbb R)$ with respect to Haar as
$y \to 0$ (Sarnak 1981 — **recall**, as 257 §8 notes the repo holds no source for it), and
the same holds against any fixed continuous weight on $\beta$. The column sum is a Riemann
sum for that integral: the sampling spacing is $\Delta\beta' = 2\gamma_x = 2y^3$ (257 §2,
measured there to $2\cdot10^{-4}$ relative), while $\beta \mapsto F(\Lambda_{y,\beta})$ is
piecewise smooth with kinks only at rationals of denominator $\le \sqrt{t}/y$, i.e. on scale
$\asymp y^2$ — coarser than the sampling by a factor $\asymp 1/(2y)$. Splitting the octave
dyadically in $y$ makes the limit uniform.

**Theorem A (proved modulo routine assembly; the equidistribution input is cited).**

$$\lim_{Y\to\infty}\frac{\mu(Y)}{Y^{1/3}} \ =\ \ln 2\cdot E[F], \qquad
E[F] = \int_{X_2} F \,d\mu_{\rm Haar}.$$

Note the contrast with the *indicator*: 257 §6 shows $\alpha_x$ advances 2–8 full cycles per
column, so $V'$ is **not** a Riemann sum for anything — which is exactly why $\mu$ is steady
($\mathrm{sd}(\mu)/\mu = 4.5\cdot10^{-5}$, $4.8\cdot10^{-6}$; 257 §3, quoted) and $V'$ is not.

## 2. Prior art: the constant is already in the repo, to ten digits

[`VERTEX_THEOREMS_25DEC.md`](../../notes/VERTEX_THEOREMS_25DEC.md) §0, Lemma 0, line 28:

$$C_v = \frac{2I}{\pi^2} = 0.549672, \qquad c' := 2^{1/3}C_v = \frac{2^{4/3}I}{\pi^2} = 0.69253,
\qquad I = \int_0^\infty \lambda^{-1/3}P_{\rm edge}(\lambda)\,d\lambda = 2.712521697793 \pm 3\cdot10^{-10}$$

($I$ computed in h81 / section 114 by the closed form of $P_{\rm edge}$ with an exact tail
series, cross-checked by h76 / section 112 and by Monte Carlo; the Balog–Deshouillers
published digits $3.453\ldots$ for $4I/\pi$ agree). Hand arithmetic:
$2^{4/3} = 2.5198421$, $2.5198421 \times 2.7125217 = 6.8351269$, $\div\,\pi^2 = 9.8696044$
gives $c' = 0.6925430$.

And section 249 (line 2205) *defines* the block main term as
$\mu_{\rm block} = \delta^{-1}\!\cdot\!\delta\,c'\ln2\,Y^{1/3}$, i.e. $\mu = c'\ln2\,Y^{1/3}$,
and models $b_x$ by $c'\gamma_x^{1/3}$. So:

$$c'\ln 2 = 0.6925430 \times 0.6931472 = \mathbf{0.4800337}.$$

Against 257 §3's measurements: $0.4800534 \pm 0.0000023$ at $Y = 10^{10}$ and
$0.4801495 \pm 0.0000215$ at $10^8$. The agreement is $4\cdot10^{-5}$ relative at $10^{10}$ —
formally $9\sigma$ of that error bar, but the bar is a sampling error only and the two decades
differ from each other by $10^{-4}$, which is the finite-$y$ correction
($y \asymp Y^{-1/6}$, so $y \approx 0.046$ and $0.021$ on the two decades; the closed-horocycle
error term is $O(y^{1/2})$ pointwise in $\beta$, much reduced by the $\beta$-average).

**So the answer to the directive's item 2 is: the constant $0.48005$ is not new.** It is
$c'\ln2$, and $c'$ has been in the repo since the vertex programme with ten digits. 257 §3's
"certify $0.480053$" is a re-measurement of $c'\ln 2$, not a new object.

## 3. What *is* new: $c'$ as an integral over the space of lattices

Theorem A says $c' = E[F]$. The two sides are built from entirely different objects — the
left from the lattice-line model of a dilated convex curve ($P_{\rm edge}(\lambda)$, arcs on a
circle, $I$), the right from a single min-functional on $X_2$. So Theorem A plus §2 asserts

$$\boxed{\ \int_{X_2} \min_{(\xi,\zeta)\in\Lambda,\ \xi>0}\big(\xi^2 + |\zeta|\big)\,d\mu_{\rm Haar}
\ =\ \frac{2^{4/3}}{\pi^2}\int_0^\infty \lambda^{-1/3}P_{\rm edge}(\lambda)\,d\lambda\ }$$

**Status: conjecture with four-digit evidence.** The right side is $0.6925430$ to seven
digits; the left side is known here only through $\mu$, i.e. $0.69257 \pm 0.0002$ once the
finite-$Y$ drift is allowed for. No direct evaluation of the left side was possible in this
fork. Two remarks on how it would be settled:

**(a) Tail form.** $F \le t$ iff $\Lambda$ meets $S_t = \{\xi^2+|\zeta| \le t,\ \xi>0\}$. Since
$\Lambda = -\Lambda$, this is $\Lambda \cap S_t^{\rm sym} \ne \{0\}$ with
$S_t^{\rm sym} = \{\xi^2+|\zeta|\le t\}$ convex, symmetric, of area $\tfrac83 t^{3/2}$. And
$S_t^{\rm sym} = \mathrm{diag}(t^{1/2},t)\,K = t^{3/4}\,g_t K$ with
$g_t = \mathrm{diag}(t^{-1/4},t^{1/4}) \in \mathrm{SL}(2,\mathbb R)$ and $K = S_1^{\rm sym}$, so by
invariance of Haar, $P(F>t) = p(t^{3/4})$ with $p(r) = P(\Lambda \cap rK = \{0\})$, and

$$E[F] \ =\ \int_0^\infty p(t^{3/4})\,dt \ =\ \frac43\int_0^{\sqrt{3/2}} p(r)\,r^{1/3}\,dr .$$

**(b) Suspension form.** The geodesic flow on $X_2$ is the suspension of the natural extension
of the Gauss map (density $(1+xy)^{-2}$ on $[0,1]^2$) with roof $2\ln(1/x)$ (**recall**,
standard). With $\int_0^1 (1+xy)^{-2}dy = (1+x)^{-1}$ and
$\int_0^1 \frac{-\ln x}{1+x}dx = \pi^2/12$, the total mass is
$2\cdot\pi^2/12 = \pi^2/6$ — the $\zeta(2)$ that must appear — so

$$E[F] \ =\ \frac{6}{\pi^2}\int_0^1\!\!\int_0^1\!\!\int_0^{2\ln(1/x)}
F\big(\Lambda(x,y,s)\big)\,ds\,\frac{dx\,dy}{(1+xy)^2},$$

where $(x,y)$ are the future/past continued-fraction coordinates and $s$ the scale. Only the
staircase points with $\xi,\,\zeta = O(1)$ can attain the minimum, so $F$ depends on finitely
many partial quotients up to an exponentially small tail: this is the form I would evaluate,
with the fundamental-domain quadrature of $(z,\theta)$ as the independent second method
required by CLAUDE.md.

## 4. Two bounds that are proved outright (no computation needed)

**Theorem B (proved).** If $\Lambda$ is unimodular and has no nonzero point on the
$\zeta$-axis, then $F(\Lambda) \le (3/2)^{2/3} = 1.310371$.

*Proof.* For $t > (3/2)^{2/3}$ the body $S_t^{\rm sym}$ is convex, symmetric and of area
$\tfrac83 t^{3/2} > 4$, so by Minkowski it contains a nonzero point of $\Lambda$; that point
has $\xi \ne 0$ by hypothesis, and $-$ it if necessary, so $F(\Lambda) \le t$. Let
$t \downarrow (3/2)^{2/3}$. $\square$

The hypothesis holds for every band lattice: a point with $\xi = 0$ is $(0,-m/y)$,
$|\zeta| \ge 1/y_x = x/Y^{1/3} \ge \tfrac12 Y^{1/6} > 1.311$ for $Y \ge 400$.

**Corollary B′ (proved; pointwise where 251 had only a mean).** The pair span of section 251
satisfies, for every column of the band and every $Y \ge 400$,

$$L_x = b_x\,x = Y^{1/3}F(\Lambda_x) \ \le\ 1.310371\,Y^{1/3},$$

against 251's mean $\overline{L_x} = c'Y^{1/3}$ (measured there $0.6924, 0.6874, 0.6924$).
Ratio max/mean $= 1.8921$. 251's Lemma P, the admissible window $c'/2$ of 247/249 and the
factor $2.5228$ of 249 all run on the *mean* span; B′ is the first pointwise control of it.
The constant is not sharp: $\sup_\Lambda F = \Delta(K)^{-2/3}$ with $\Delta(K)$ the critical
determinant of $K$, and Minkowski's equality case (parallelograms only) gives
$\Delta(K) > 2/3$ strictly, so $\sup F < 1.310371$ strictly. Determining $\Delta(K)$ is a
finite classical computation, not done here.

**Theorem C (proved lower bound).** $E[F] \ge 0.495268$.

*Proof.* Siegel's mean value theorem gives
$E\big[\#\{v \in \Lambda\setminus0 : v \in S_t^{\rm sym}\}\big] = \mathrm{area}(S_t^{\rm sym})
= \tfrac83t^{3/2}$; the qualifying points come in pairs $\pm v$, so the expected number with
$\xi>0$ is $\tfrac43 t^{3/2}$ and Markov gives $P(F \le t) \le \tfrac43t^{3/2}$. Hence
$E[F] \ge \int_0^{t_0}\big(1 - \tfrac43t^{3/2}\big)dt$ with $t_0 = (3/4)^{2/3} = 0.825482$,
which is $t_0 - \tfrac{8}{15}t_0^{5/2} = 0.825482 - 0.330214 = 0.495268$. $\square$

So $0.4953 \le E[F] \le 1.3104$, and the conjectured value $0.6925430$ sits at $0.53$ of the
upper bound. These two bounds are the only *proved* statements about the constant in the repo;
everything else about it is computed.

## 5. A decomposition the identity gives for free

Combining Theorem A with 257 §7's exact identity
$V' - \sum_x b_x = \sum_x[\psi(\alpha_x) - \psi(\alpha_x+b_x)]$:

$$V'(Y) - c'\ln2\,Y^{1/3}
\ =\ \underbrace{\sum_x y_x\big(F(\Lambda_x) - c'\big)}_{\text{horocycle equidistribution error}}
\ +\ \underbrace{\sum_x\big[\psi(\alpha_x) - \psi(\alpha_x+b_x)\big]}_{\text{the sawtooth of 234–255}} .$$

257 §3 (quoted) measures the first bracket at $\mathrm{sd}(\mu) = 0.010$ absolute on both
decades, against $\mathrm{sd}(V') \approx 5.6$ and $3.2$: the first term carries
$\approx 0.2\,\%$ and $0.3\,\%$ of the fluctuation. **All of the fluctuation of the vertex
count is in the sawtooth term; none of it is in the lattice term.** That is worth stating
explicitly because the programme's target (48) is a statement about the fluctuation, and this
says the homogeneous-space picture — which is what the whole of 257 built — contributes
nothing to it. It hands over the main term exactly and then stands aside.

## 6. What would settle it, precisely

One script, two methods, no new theory:

1. Evaluate $E[F]$ by quadrature over the $(z,\theta)$ fundamental domain of $X_2$
   (lattice $\Lambda_{z,\theta}$, $F$ by enumerating $|m|,|n| \le$ a few), measure
   $\tfrac{3}{\pi}\tfrac{d\sigma\,d\tau}{\tau^2}\tfrac{d\theta}{\pi}$, cusp truncated at
   $\tau \le T_0$ with the tail bounded by $F = O(\tau^{-1/2})$ there; midpoint with
   Richardson, target $10^{-7}$.
2. Evaluate it again by the suspension form (b) of §3, or by the Farey-exact
   $\int_0^1 \min_k(k^2y^3+\|k\beta\|)d\beta$ at a sequence of $y$ with the $O(y^{1/2})$
   oscillation fitted — the second method must not share code with the first.
3. Compare with $2^{4/3}I/\pi^2 = 0.6925430$, using the repo's own $I$ to ten digits.

If they agree to six digits, the identity of §3 is established numerically and
$\mu(Y) = c'\ln2\,Y^{1/3}(1+o(1))$ becomes a theorem with a constant known two ways. If they
disagree, Theorem A's equidistribution step is where to look first — most likely the
uniformity in $y$ across the octave, which I have only sketched.
