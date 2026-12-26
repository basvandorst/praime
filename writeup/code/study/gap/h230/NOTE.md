# h230. The ladder's cost accounting, redone from scratch (point 49)

Registered 23:48:49 UTC 26 Dec 2026 (`PREDICTION.txt`, `REGISTERED.sha256`); runs 23:50–00:10 UTC.
Directive: own the accounting that sections 266/268/270 got wrong three times and 272 re-priced out of
scope. Pieces defined by Taylor error $<1/M$; each piece charged its **own** length; output size derived;
both correction sets counted; full optimisation over the cut $z$ **and** over $M$.

## 1. The model

Object: $\sum_{x \le \sqrt Y}\lfloor Y/x\rfloor$ on the band, cut at $z = Y^\zeta$ (direct evaluation
below, cost $z$). At $x_0$ the degree-$d$ Taylor polynomial of $Y/x$ has remainder $\asymp Y t^{d+1}/x_0^{d+2}$,
so a piece whose error stays below $1/M$ has length

$$\ell(x_0) \;=\; \Big(\frac{x_0^{d+2}}{M\,Y}\Big)^{1/(d+1)} .$$

Per piece the harmonic-plus-correction architecture pays

$$\text{cost} \;=\; \underbrace{M}_{\text{harmonics}} \;+\; \underbrace{\Theta(\ell/M)}_{\text{(A) near-integer points of }P}
\;+\; \underbrace{\Theta(\ell/M)}_{\text{(B) floor mismatches, §272}} \;+\; \underbrace{L(\ell)}_{\text{location}} .$$

**Both correction sets are of the same order $\ell/M$** once the piece is defined at error $<1/M$ — (A) by
equidistribution, (B) because the Taylor error straddles an integer on a fraction $\asymp 1/M$ of the piece
(§3 below measures this). That is the ingredient the previous accounting lacked: at error $<1$ set (B) is
$\Theta(\ell)$ and forces $c = 1$ on its own.

Writing $x = Y^\theta$, $M = \ell^{\mu}$, $\ell = Y^{\lambda}$ and $L = \ell^{c_L}$:

$$\lambda(\theta) = \frac{\theta(d+2)-1}{d+1+\mu}, \qquad
\text{block exponent } E(\theta) = \underbrace{(\theta-\lambda)}_{\#\text{pieces}} + \underbrace{C\lambda}_{\text{per piece}},
\qquad C = \max(\mu,\,1-\mu,\,c_L).$$

## 2. Three facts, symbolic (`theory.py`, `theory.json`)

**(i) The per-piece exponent is not a free parameter.** $M + \ell/M \ge 2\sqrt\ell$, so $\max(\mu,1-\mu) \ge 1/2$
with equality at $\mu = 1/2$: the architecture forces

$$C \;=\; \max(1/2,\ c_L).$$

The $\ell/M$ term is the **output size** — the points that must be touched individually — so no choice of $M$
escapes it. Sections 266/268/270/272 all treated $c$ as free; it is not.

**(ii) The profile is top-dominated, so the cut is never binding.**

$$\frac{\partial E}{\partial \theta} \;=\; \frac{C\,(d+1)}{d+2-C} \;>\; 0 \quad\text{for every } C>0,$$

hence the maximum sits at $\theta = 1/2$ for every $d$ and every $C$, and the optimal $z$ is just the
degeneracy scale $Y^{1/(d+2)}$ where $\ell = 1$ (grid: $z$ non-binding at all eight degrees). **This is why
272's dominant-scale estimate was right** even though it skipped the optimisation over $z$.

**(iii) The total.** With the minimal admissible $\mu$,

$$\boxed{\;T(d,C) \;=\; Y^{\frac{2-C+Cd}{2\,(d+2-C)}}\;}\qquad\text{and at } C=\tfrac12:\quad
T \;=\; Y^{\frac{d+3}{2(2d+3)}} .$$

Cross-checks that the framework reproduces the chain: feeding it the **old** error-$<1$ pieces returns
$(d+2)/(4(d+1))$ at $C=1/2$ (270's P5) and $(1+cd)/(2(d+1))$ in general, whose tie with $Y^{1/3}$ is
$(2d-1)/(3d)$ (272's P1) — both recovered exactly, so the difference is the piece definition alone.

## 3. The corrected table (`grid.py`, `grid2.py`, `grid.json`, `grid2.json`)

| $d$ | $\ell$ at the top | total, $C=1/2$ | value | $c^{\ast\ast}(d) = \dfrac{2(d-1)}{3d-1}$ | beats $Y^{1/3}$? |
|---|---|---|---|---|---|
| 1 | $Y^{1/5}$ | $2/5$ | 0.400000 | $0$ | no |
| 2 | $Y^{2/7}$ | $5/14$ | 0.357143 | $2/5$ | no |
| 3 | $Y^{1/3}$ | $1/3$ | 0.333333 | $1/2$ | **ties** |
| 4 | $Y^{4/11}$ | $7/22$ | 0.318182 | $6/11$ | **yes** |
| 5 | $Y^{5/13}$ | $4/13$ | 0.307692 | $4/7$ | yes |
| 6 | $Y^{2/5}$ | $3/10$ | 0.300000 | $10/17$ | yes |
| 7 | $Y^{7/17}$ | $5/17$ | 0.294118 | $3/5$ | yes |
| 8 | $Y^{8/19}$ | $11/38$ | 0.289474 | $14/23$ | yes |
| $\infty$ | — | $1/4$ | 0.250000 | $2/3$ | — |

An independent grid optimiser over $(\theta,\mu,\zeta)$ — no closed form used — returns these to
$|{\rm err}| \le 5.6\cdot10^{-17}$ at all eight degrees (h227's standard was $3.3\cdot10^{-9}$), and agrees
with $T(d,C)$ for $c_L = 0, 0.25, 0.5, 0.6, 0.75, 1.0$ to $0$ or $5.7\cdot10^{-5}$ (the latter grid
resolution: the optimal $\mu = 1-c_L$ falls off a 2001-point grid).

**The requirement, corrected a fourth time.** Beating $Y^{1/3}$ needs $C < c^{\ast\ast}(d) = 2(d-1)/(3d-1)$,
not 272's $(2d-1)/(3d)$ (266: $c<1$; 268: $c<1/(d+2)$; 270: a batch factor $\ell^{1/4}$). Against the forced
floor $C \ge 1/2$: **$d=2$ is impossible** (it would need $C < 2/5$), **$d=3$ is an exact knife-edge**
($1/2$ against $1/2$), and **$d=4$ is the first feasible degree**, with slack $6/11-1/2 = 1/22 = 0.0455$.
272's knife-edge at $d=2$ moves to $d=3$ for the same reason it existed: the output size.

**The decisive row, and it is stronger than 272's verdict.** With the only *complete* locators in hand —
the scan and the wraps, both $c_L = 1$ (§272, $0$ misses and $0$ false positives, cost $\ge\ell$) —

$$T(d,1) = Y^{1/2}\quad\text{for every } d .$$

The ladder does not merely fail to beat $Y^{1/3}$: at $c_L = 1$ it collapses to **direct evaluation of the
whole band**, at every degree. Grid confirms $0.5000000$ at $d = 2,3,4,5$.

**Why $d=1$ reads $2/5$ and not $1/3$.** The table prices degree 1 *in this architecture*. The classical
$Y^{1/3}$ algorithms are not in it: on a Farey cell the lattice points under the hyperbola coincide with
those under the tangent **exactly**, by convexity and the mediant structure — no Taylor error, no set (A),
no set (B), no harmonics. The $Y^{1/3}$ benchmark therefore comes from outside, which is precisely why the
harmonic architecture must climb to $d=4$ to beat it, and why "the $d=2$ rung" was never a rung.

## 4. Empirical (`emp.py`, `emp.json`, `cost.py`, `cost.json`)

Generic instances throughout ($Y = 10^k+7$, $x_0 = \lfloor Y^\theta\rceil+1$), after §272's degeneracy lesson;
floors by exact `Fraction` against integer `//`.

**P3(a) — set (B) at error $<1$, fraction $1/(d+2)$**, independent reproduction of 272: ratios to the
prediction $0.986, 1.012, 1.024, 0.985$ ($d=2$) and $0.956, 0.986, 0.959, 1.058$ ($d=3$).
**Held out, $d=4$ (prediction $1/6$): $0.1550$ and $0.1532$, ratios $0.930$ and $0.919$** — inside the
registered 10 %, at the edge.

**P3(b) — set (B) at error $<1/M$, count $\ell/(M(d+2))$**, the new ingredient: ratios $0.976, 0.968, 0.922$
($d=2$, $M=4,16,64$) and $1.090, 0.840, 1.040$ ($d=3$), all inside the registered 25 %. So (A) and (B) are
the same order and the balance $M \asymp \sqrt\ell$ stands.

**P4 — the self-consistent length.** Iterating $\ell \mapsto (x_0^{d+2}/(\sqrt\ell\,Y))^{1/(d+1)}$ to its fixed
point returns $Y^{d/(2d+3)}$ to **ratio $1.0000$ at nine of nine** $(d,Y)$ pairs, $d=2,3,4$, $Y=10^{10},10^{12},10^{14}$.

**P5 — the measured total, location free.** Summing $(1/\ell)(M+\ell/M)$ over the band with $z$ at the
degeneracy scale, $Y = 10^8 \dots 10^{16}$ ($10^{16}$ held out): fitted exponents
$0.36245, 0.33665, 0.32056$ against $5/14, 1/3, 7/22 = 0.35714, 0.33333, 0.31818$ — differences
$0.0053, 0.0033, 0.0024$, inside the registered $0.02$. The residual is a prefactor that drifts
($T/Y^{\rm pred} = 4.16 \to 4.60$ at $d=2$, $4.19\to4.39$ at $d=4$), i.e. **a mild logarithmic factor rides on
the power**, consistent with h225's $Y^{1/3}\ln Y$; the fitted slopes sit slightly above the closed form for
that reason, not because the exponent differs.

## 5. Is the win at $d \ge 4$ real?

No, and two independent ingredients are missing, both outside anything verified in this repo:

1. **A polylog exponential-sum primitive at degree $\ge 4$.** The architecture needs $\sum_{t<\ell}e(m P(t))$
   for each $m \le M$ in polylog. Hiary's theta algorithm is **degree 2**; his cubic work is degree 3; degree
   $\ge4$ is nothing we have, and both are *recall* here (no network, `references/` holds neither). Without it
   the "$M$ harmonics" term is not $M$ operations.
2. **Location at $\ell^{\le 6/11}$.** §272 proved the two complete locators cost $\ge\ell$, and its barrier —
   the degree-2 near-integer set has a gap alphabet of size $\Theta(\ell)$ against three at degree 1 — gets
   worse with degree, not better.

Costs assumed free in the table: location entirely, and the per-harmonic evaluation. Costs derived: the piece
length, both correction-set sizes, the output floor, the piece count, the cut. **Therefore no assembly was
attempted** — a verified end-to-end rung would have needed primitive (1), which does not exist, and claiming a
rung without it would repeat the chain's own failure mode. No point.

## 6. Registered scoring, and my own errors

**P1 holds** in its conclusion (closed form, top-domination, $z$ non-binding, grid to $5.6\cdot10^{-17}$) but
**its derivation as registered was flawed**: I wrote the per-piece cost as $\ell^c$ with $\mu = 1-c$ forced,
conflating the primitive's exponent with the piece definition, so `grid.py` ignored $c$ except through the
constraint $\mu \ge 1-c$ and disagreed with the closed form by up to $5.6\cdot10^{-2}$ away from $c=1/2$.
`grid2.py` carries $c_L$ explicitly and shows the resolution: $C = \max(1/2, c_L)$ is forced, the closed form
is right at $C$, and $c$ was never a free parameter. **P2 holds** as the corrected requirement, with the
sharpening that $c^{\ast\ast}$ binds only on a primitive that bypasses the output floor. **P3(a), P3(b), P4,
P5 hold**, P3(a)'s held-out $d=4$ at the 8 % edge of its 10 % band. **P6 holds** — no rung beats $Y^{1/3}$
with primitives we have, and the stronger statement $T(d,1) = Y^{1/2}$ emerged from the same grid.

Other own errors: `grid.py`'s first `best_per_theta` update used a branch on `mu == mus[0]` that is fragile if
the grid's first point moves (it worked here, and `grid2.py` drops it); and `cost.py` needed `np.trapezoid`
with a `np.trapz` fallback across numpy versions.
