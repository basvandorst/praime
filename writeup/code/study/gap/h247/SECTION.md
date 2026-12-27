## 290. Idea 22 (two-dimensional theta sums): **disproved at its premise** — the binary form exists but is the free part, and granting the idea would grant class numbers

Idea 22 proposes treating the harmonic index $m$ and the summation variable $t$ jointly,
on the ground that $\sum_{m \le M}\sum_t m^{-1}e(m(\alpha t^2 + \beta t))$ is "a theta sum
of a binary quadratic form after removing $1/m$ by partial summation", and that Siegel's
renormalisation would then remove the harmonic count $M$ from the cost. Its stated killer
is the continuous spectrum of indefinite forms. The idea fails earlier than that, and the
measurement in item 5 shows its *motivation* was nonetheless sound.

**1. There is no binary quadratic form (symbolic, `gap/h247/form.py`).** The joint phase
$\phi(m,t) = m(\alpha t^2 + \beta t + \gamma)$ has total degree $3$, with monomials
$m t^2,\, m t,\, m$. Its Hessian in $(m,t)$ is

$$\mathrm{Hess}\,\phi = \begin{pmatrix} 0 & 2\alpha t + \beta \\ 2\alpha t + \beta & 2\alpha m\end{pmatrix},\qquad \det = -(2\alpha t + \beta)^2,$$

with $\partial_t \det = -4\alpha(2\alpha t + \beta) \not\equiv 0$: the Hessian is **not
constant**, and the best binary-quadratic-form fit to $\phi$ is $b = \beta$, $a = c = 0$,
leaving the residual $\alpha m t^2 + \gamma m$ — the leading term is irreducibly cubic. A
theta sum needs a quadratic form, i.e. a constant Hessian. Siegel renormalisation
therefore has no object to act on, and "indefinite forms have continuous spectrum" never
becomes relevant. This is the same shape of failure as section 278 (idea 9), where the
Hessian was identically rank one, but by a different mechanism: here the obstruction is
degree, not rank.

**2. The quadratic part exists and is exactly the free part.** The quadratic monomials of
$\phi$ amount to $\beta\,m t$ alone — an indefinite binary form, $\det = -\beta^2/4$, so
the object idea 22 anticipated is genuinely present. But $\sum_{m \le M}\sum_{t<\ell}
e(\beta m t)$ factorises into geometric series and costs $O(1)$ to evaluate: it carries no
information about the floor sum. All of the cost lives in the cubic remainder
$\alpha m t^2$. The idea's own killer addresses the part that is free.

**3. Granting the idea grants the conclusion.** $\phi$ is *linear* in $m$, so
$\sum_{m\le M} m^{-1}e(mP(t))$ is the truncated sawtooth evaluated at $P(t)$, and the
"two-dimensional theta sum" $T_M$ is the object $\Psi_M$ itself: $\Psi_M = -\pi^{-1}\,
\mathrm{Im}\,T_M$. Verified by summing in the opposite order ($t$-outer against
$m$-outer) on 28 pieces: maximum discrepancy $4.26\times10^{-13}$. Hence any algorithm for
the joint sum *is* an exact quadratic floor-sum algorithm, which by section 285 computes
$h(-q)$ at a prime full period from one floor sum and one Legendre symbol. Idea 22's
hypothesis is equivalent to polylog class numbers, not a route to them.

**4. Pricing does *not* kill it, contrary to the brief this section was written from.**
Granting a polylog two-dimensional algorithm outright and taking $M = M_{\rm stable}
\approx \ell/5$ (section 286), the near-divisor correction count is $n_{\rm exc} \approx
2\ell/M \approx 10 = O(1)$ (section 288), so the piece would cost polylog and the wall
*would* break. Both $\sqrt{\ell}$ floors of sections 286 and 288 arise from paying per
harmonic, and a method that removes $M$ escapes both. The premise is the only barrier;
the expectation that output size would still bind is recorded here as refuted.

**5. What runs in the idea's favour: the $m$-wise triangle inequality loses a power.**
With $\mathrm{inner}_m = \sum_t e(mP(t))$ and the bound
$\mathcal B_M = \sum_{m\le M}|\mathrm{inner}_m|/(\pi m)$ that treating harmonics
separately gives:

| quantity | exponent in $\ell$ | $R^2$ |
|---|---|---|
| $\mathcal B_M$ | 0.619 (round $x_0$) / 0.542 (random $x_0$) | 0.88 / 0.87 |
| $\lvert\Psi_M\rvert$ | 0.056 / $-0.009$ | **0.003 / 0.000** |
| $R = \lvert\Psi_M\rvert/\mathcal B_M$ | $-0.563$ / $-0.551$ | 0.30 / 0.19 |

So $\mathcal B_M \approx 0.21\text{–}0.26\,\sqrt{\ell}\,\ln M$ (a good fit) while
$|\Psi_M|$ shows no measurable growth across $\ell = 235\ldots29472$ (values roughly
5–30), and $R$ falls with scale: medians $0.373, 0.209, 0.126$ at $Y = 10^8, 10^{10},
10^{12}$ and $0.128, 0.032$ for random $x_0$ at $10^{10}, 10^{12}$. Harmonic-by-harmonic
estimation discards about a factor $\ell^{1/2}$. Inner sums are Gauss-sized throughout:
median $|\mathrm{inner}_m|/\sqrt\ell = 0.882, 0.911, 0.905$ and $0.869, 0.872$.

**6. Control and held-out.** Round $x_0$ are commensurate with $Y = 10^k$ and carry median
2–4 exact-integer points; random odd $x_0$ give $n_{\rm int} = 0$ in 10 of 10 pieces and
*more* cancellation, so the quoted figures are the conservative ones. Held out at
$Y = 10^{13}$ after the verdict was hashed ($\ell = 11696, 21524, 29472$): $R = 0.3035,
0.0067, 0.0692$ and median $|\mathrm{inner}_m|/\sqrt\ell = 0.866, 0.887, 0.894$, both
clauses holding.

**Registration.** No clause failed outright (C1 symbolic; C2 $4.26\mathrm{e}{-13}$; C3's
interval held with 0 of 15 violations; C4–C7 held). But **C3's model is refuted**: it was
registered as $R \sim 1/\ln M$, a logarithmic loss, and item 5 shows the loss is a power —
the registered interval $[0.2,3.0]$ for $R\ln M$ was too wide to discriminate, which is a
defect of the registration rather than a success of it.

**Owed.** $|\Psi_M| = O(1)$ is *not* established ($R^2 = 0.00$, scatter 5–30); only "far
below $\sqrt\ell\ln M$" is supported. The exponent $-0.55$ for $R$ is indicative only.
Whether the power lost in $m$ could be recovered by anything short of a complete
floor-sum algorithm is open — item 3 says only that any complete such method is the
primitive itself.

*Literature (Siegel, Hiary, Marklof, Cellarosi, Shale–Weil, theta renormalisation) is
recall; `references/` holds only Bourgain–Watt and Li–Yang. Items 1–4 are symbolic or
arithmetic and depend on no recalled cost exponent.*
