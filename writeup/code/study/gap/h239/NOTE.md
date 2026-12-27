# h239 — idea 13 (change the algorithm on the top third)

Registered 09:50 UTC 27 Dec 2026 (`PREDICTION.txt`, `REGISTERED.sha256`), run 09:52–10:05 UTC.
Files: `route.py` (variants A and B, fluctuation, held-out), `scale.py` (the cost curve in the cell
scale), `route_main.json`, `route_fluct.json`, `route_heldout.json`, `scale.json`.

## What idea 13 proposes, and why it is legitimate in principle

Point 48 of the plan is "the cost made exact at every prime": today Theorem P gives
$c'p^{1/3}\ln(A/z)$ vertices at *almost* every prime. The cost is the hull walk's, and the hull
walk's cost is the vertex count, so 48 is Theorem N. Idea 13 observes that 48 does not ask for the
optimal algorithm: a different procedure whose cost is provable at every $Y$ earns the point with a
different constant. So the trade is real, and h197's PATH 1 ("change the band") is not the same move.

## 1. The killer's premise holds: the top third is exactly one third

Vertex density is uniform per unit $\log x$, so with $B = \lfloor Y^{4/9}\rfloor$, $A = \lfloor\sqrt
Y\rfloor$ (h197's definition) $\ln(A/B) = \tfrac1{18}\ln Y$ and $V_{\rm top} = c'Y^{1/3}\ln(A/B)$.
Measured $V_{\rm top}/\mu_{\rm top}$: 0.9452, 1.0086, 0.9968, 0.9920 at $10^8, 10^{10}, 10^{12},
4\cdot10^{12}$; share of the band's vertices 0.3116, 0.3172, 0.3210 → $1/3$. Positive proportion.

## 2. Variant A (direct evaluation) is dead by a power

Cost = columns = $A - B$, exponent $1/2$ asymptotically. Ratio to the hull walk 20.6, 37.5, 74.0,
91.1 — a factor $Y^{1/6}$.

## 3. Variant B (fixed Farey windows): the exchange law

Cover $(B,A]$ by windows of length $w = \lfloor c\,K_0\rfloor$, $K_0 = 1.1447\,xY^{-1/3}$, and on
each use the linear model at the window foot, whose floor is the exact integer
$\lfloor Y/x_0 - (Y/x_0^2)t\rfloor = \lfloor Y(x_0-t)/x_0^2\rfloor$ (0 failures of 20000 in exact
rationals). A *correction* is a column where the true floor differs.

$$\text{cost}(c) = \frac{0.8736}{c}\bigl(1 + 0.481\,c^3\bigr)\,Y^{1/3}\ln(A/B).$$

Both factors confirmed at $10^{10}$ and $10^{12}$ (agreeing to 3 digits at every $c$); the $c^3$ law
holds to 1–3 % over $0.25 \le c \le 3$, a factor 12 in $c$. The window count is the deterministic
part, the corrections the fluctuating one.

- **Optimum $c = 1.013$** (derived from the law) — so $K_0$ is the cost-optimal window scale, not
  only the scale at which the local parametrisation is correct. Measured minimum at $c \approx 1$
  (total 1.3200, 1.3209 against 1.3519 at $c = 0.88$ and 1.5544 at $c = 1.5$).
- At $c = 1$ the route costs $1.91\,V_{\rm top}$ and the corrections are a third of it (share 0.325,
  0.332).
- **It fluctuates more, not less.** Over 30 $Y$ in $[10^8,10^9]$, detrended by $Y^{1/3}\ln(A/B)$:
  $N_{\rm win}$ rel. sd $0.00300$ (all of it the rounding of $w$ — no arithmetic input), corrections
  rel. sd $0.0660$ = **4.07×** the vertex count's $0.01623$, correlation with the vertex count
  $-0.044$, so they add instead of cancelling; total rel. sd $0.01863$ = **1.15×** the hull walk's.
- **The exchange.** To hold the fluctuating share to $\varepsilon$ take $c = (\varepsilon/0.481)^{1/3}$,
  and the constant becomes $0.8736/c = 0.683\,\varepsilon^{-1/3}$. At fixed $c$ the share is
  scale-free (0.0051/0.0083 at $c = 0.25$; 0.325/0.332 at $c = 1$), so it never vanishes with $Y$.
  A provable cost and an exact constant are exchanged at rate $\varepsilon^{-1/3}$: no finite $c$ gives both.
- **Worst case is $\Theta(w)$.** Largest correction count in one window 9, 20, 44, 69 at the four
  scales (growth $\asymp Y^{1/6} \asymp K_0$), and $c_{\max}/w = 0.38$–$0.49$ at every $c$ and every
  scale. The histogram at $4\cdot10^{12}$: 13210 windows with 0, 8112 with 1, a tail to 69. A
  worst-case-per-window bound therefore degenerates to variant A; only the average helps, and the
  average at every $Y$ is the every-$Y$ statement we lack.

Units: both routes are counted in steps of polylog cost each (h197's counter gives 291 weighted ops
per vertex at $10^{12}$; a window costs one $Y \bmod x_0^2$ and one Euclid). Stated as an assumption,
not measured here.

## Verdict

**Idea 13 is disproved as a route to 48, and priced.** It does not remove the obstruction, it
relabels it: from a threshold count of the vertex event at resolution $Y^{-\eta}$ to a threshold
count of $\{$linear$\}$ at the same resolution $\gamma^{1/3}$, which is 4× noisier and independent.
The one gain is positive: $K_0$ is now derived as the cost-optimal scale.

## Registered clauses that failed

- **P1** at $10^8$: 0.9452 against $[0.96,1.04]$ — finite size; holds at the three larger scales.
- **P2** both clauses: fitted exponent 0.522, not $0.500 \pm 0.003$ (the $Y^{4/9}$ subtraction; the
  asymptote is $1/2$); ratio 74.0 at $10^{12}$ against the predicted $\ge 90$ (reached at $4\cdot10^{12}$).
- **P3** at $10^8$, $10^{10}$: $N_{\rm win}$ ratio 1.0384, 1.0201 against $[0.97,1.03]$ (the floor of
  $w$; the sequence converges 1.0384, 1.0201, 1.0107, 1.0088); $N_{\rm win}/V = 1.386$ at $10^8$
  against $[1.20,1.33]$.
- **P5** three clauses: mean corrections per window 0.481, 0.496 — marginally below the registered
  0.5; corrections/$V_{\rm top}$ 0.74, 0.61, 0.64, 0.65 against $[1.0,3.0]$ (corrections are *fewer*
  than vertices); max per window 20, 44, 69 against the predicted $\le 12$. The last failed against
  my own guess of boundedness, and it is what kills the per-window worst case — the failure
  strengthens the verdict rather than supporting it.
- **P4** held at the boundary (0.00300 against "< 0.003"). **P6** held.
