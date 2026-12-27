## 286. Idea 18 (Hiary's theta algorithm as the engine): **disproved — the engine makes the already-cheapest term cheap, and the harmonic count is linear in the piece**

**What was tested.** On a degree-2 piece at $x_0$ with $t = 0,\dots,\ell-1$, $\ell = (x_0^4/Y)^{1/3}$, the Taylor polynomial is

$$P(t) = \frac{Y}{x_0} - \frac{Y}{x_0^2}t + \frac{Y}{x_0^3}t^2 = \frac{Y(x_0^2 - x_0t + t^2)}{x_0^3} = \frac{N_t}{D},$$

an exact ratio of integers, so $\sum_t\lfloor P(t)\rfloor$ is computed by integer division with no rounding anywhere. Writing $\lfloor u\rfloor = u - \tfrac12 - \psi(u)$, the identity

$$S \;=\; \sum_t\Bigl(P(t)-\tfrac12\Bigr) \;-\; \Psi,\qquad \Psi = \sum_t \psi(P(t)) = \frac{1}{D}\sum_t (N_t \bmod D) - \frac{\ell}{2}$$

was verified in exact rationals, and it reduces the question to the sawtooth sums alone, which are $O(\ell)$ — so no large-number cancellation enters the measurement. With $\Psi_M$ the $M$-harmonic truncation, $\operatorname{round}(S_M) = S$ exactly when $|\Psi_M - \Psi| < 1/2$. $M_{\rm stable}$ is the least $M$ beyond which this holds for every larger $M$ up to the cap ($M_{\rm first}$, the first crossing, is an accident of sign and is reported but not used). 90 pieces, $Y = 10^8, 10^{10}, 10^{12}$, $\ell$ from 19 to 1475, no censoring.

**1. The precision side of the stated killer fails outright.** If each harmonic $\sum_t e(mP(t))$ is known to absolute error $\varepsilon$, the induced error in $\Psi_M$ is at most $\varepsilon H_M/\pi$ with $H_M = \sum_{m\le M}1/m$, so exactness survives while $\varepsilon \lesssim \pi/(4H_M) \asymp \pi/(4\ln M)$ and

$$\log(1/\varepsilon) = O(\log\log \ell).$$

Measured by injecting uniform absolute noise into every harmonic and taking the largest $\varepsilon$ surviving 20 of 20 trials: $\varepsilon_{\rm break} = 0.75, 0.56, 0.75, 0.56, 0.56, 1.00$ at six pieces, i.e. $\varepsilon_{\rm break}H_M/\pi = 0.545, 0.891, 0.358, 0.626, 0.486, 0.584$. **Absolute precision of order one per harmonic suffices.** Hiary's $\mathrm{poly}(\log N, \log(1/\varepsilon))$ is therefore paid at a negligible precision budget; exactness does not need $\varepsilon$ exponentially small, nor even polynomially small.

**2. The harmonic-count side holds, and is linear.** Over the 90 pieces

$$\log M_{\rm stable} = 0.981\,\log \ell - 1.35,\qquad\text{i.e.}\qquad M_{\rm exact} \approx 0.26\,\ell^{0.98} \approx \ell/5,$$

with median $M/\ell = 0.208, 0.195, 0.194$ at the three scales. This is **linear in the piece length, not $\sqrt\ell$**: $M/\sqrt\ell$ rises by 2.87 across the $\ell$-terciles (1.649, 2.427, 4.727). So the naive harmonic route needs $\Theta(\ell)$ harmonics, and at polylog apiece the piece costs $\ell\cdot\mathrm{polylog}$ — no better than evaluating its $\ell$ floors directly. Held out at $Y = 10^{13}$, $\ell = 2414$–$3406$, run after the verdict was written: median $M_{\rm stable} = 550$ against 519 predicted from the fitted $\kappa$ (ratio 0.944), and median $M/\ell = 0.2102$ against the main run's 0.19–0.21 — the linear law survives a decade of $\ell$ it was not fitted on.

**3. The near-divisor mechanism, in its exact form.** $M_{\rm stable}$ is driven jointly by $\ell$ and by $\min_t\lVert P(t)\rVert$ (joint fit $\log M = 0.373\log\ell + 0.609\log(1/\min\lVert P\rVert) - 2.12$, $R^2 = 0.771$), with $\kappa = \mathrm{median}[M\min\lVert P\rVert] = 0.076$ and $\mathrm{median}[\ell\min\lVert P\rVert] = 0.328$ — equidistribution, so generically $\min\lVert P\rVert \asymp 1/(3\ell)$ and item 2 follows. The tail is heavy and grows with scale: $\max M/\mathrm{median}\,M = 12.0, 17.7, 66.0$. At an **exact** divisor the route fails for every $M$: when $x_0 \mid Y$ the value $P(0) = Y/x_0$ is an integer, where $\psi = -\tfrac12$ but the Fourier series converges to $0$, so the deficit is exactly $\tfrac12$ per integer point and never decays — measured $\lvert\Psi_M - \Psi\rvert \to 0.988$ at $Y = 10^8$, $x_0 = 4000$ (two integer points). Those points must be located exactly, which is idea 20's business, not idea 18's.

**4. Why none of this moves the exponent.** Proposition 3 of `PAPER_BARRIER_27DEC.md` charges the architecture $M$ harmonics, $\Theta(\ell/M)$ near-integer corrections, $\Theta(\ell/M)$ floor mismatches and $\ell^{c_L}$ location, giving $C = \max(1/2, c_L)$. The harmonic term is already charged at **one unit per harmonic** — the floor for emitting $M$ numbers — so an engine costing polylog per harmonic cannot reduce it. Exactly:

$$\min_M\Bigl[M\,w + \frac{\ell}{M}\Bigr] = 2\sqrt{w\ell},$$

whose exponent is $1/2$ for every $w$ polylog in $\ell$, and remains $1/2$ even for $w$ *shrinking* like $1/\log^3\ell$, because the $\ell/M$ term is the size of the output. Confirmed numerically at four weightings (0.5000, 0.5000, and 0.6214/0.3666 as log-contaminated local slopes over $10^2$–$10^{10}$, where the closed form is the correct statement). **Idea 18 changes neither the exponent nor the constant inside this architecture.** Either you pay $\Theta(\ell)$ harmonics and no corrections (item 2), or $\sqrt\ell$ harmonics and $\sqrt\ell$ located corrections (Proposition 3) — both are $\ge \ell^{1/2}$, and $\ell^{1/2}$ is the output floor. The engine certifies an assumption already made at its most optimistic.

**Registered clauses that failed.** Four of seven, three of them against the direction of the verdict. **C1 failed twice**: $r = 0.854$ against a registered $\ge 0.90$, and $\kappa = 0.076$ against a registered $[0.3,1.0]$ — I had predicted the pointwise bound $1/(M\lVert u\rVert)$ would set the threshold, but the error is a *sum* over $t$ with cancellation among the tail harmonics, so the true constant is an order of magnitude smaller. **C2 failed**: median $M/\ell = 0.19$–$0.21$ against a registered $[0.5,5.0]$ — fewer harmonics than I predicted, i.e. the idea does better than I allowed, and the correct reading is that the exponent in $\ell$ is 1 (C3, which held at 2.87) while the constant is $1/5$. C3, C4, C5, C6 and C7 held. The failures matter: they show the harmonic count is governed not by the nearest-integer spacing alone but by the continued fraction of the linear coefficient $Y/x_0^2$ — the Farey structure again, one level down.

**Dependency and what is recalled.** Hiary (2011), quadratic sums to absolute precision $\varepsilon$ in $\mathrm{poly}(\log N, \log(1/\varepsilon))$ by iterated theta renormalisation, is **recall only**: `references/` holds just Bourgain–Watt and Li–Yang, so neither the statement nor its cost exponent could be checked here. Nothing above depends on that exponent — items 2, 3 and 4 need only that the per-harmonic cost is at least one unit, which is unconditional. Item 1 is what would license the recalled theorem's use, and it passes. If the chain is ever to need an **exact** quadratic sum rather than an $\varepsilon$-accurate one, that is idea 17 and is not settled here.
