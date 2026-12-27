## 309. Idea 42 (a three-variable hyperbola method for $D(Y) \bmod 4$): **disproved — the identity it states is false, the repair lands on the wall, and the split does not redistribute but *levels* at $Y^{1/2}$** (h265; [`../gap/h265/NOTE.md`](../gap/h265/NOTE.md), `ident.py`, `cost.py`, `collapse.py`, `distcost.py`, `parity.py`, `heldout.py`, `s4fix.py`, `liouville.py`, eight json)

Idea 42 proposes to write the locator's object as $\sum_m \pi(Y/m^2) \bmod 2$ and split the $m$-sum by the hyperbola method, and offers its own killer: "the $m = 1$ term is the whole problem; the method only redistributes the cost". The killer points the right way and understates the case twice. All counts below are exact integers; all exponents exact rationals. Registered before any run, verdict hashed before the held-out run.

**1. The identity as stated is false, and fails like a fair coin.** From section 136, $D(Y) \equiv \lfloor\sqrt Y\rfloor \pmod 2$, so the object is $D_{\rm half}(Y) = \sum_{a \le \sqrt Y}\lfloor Y/a\rfloor$, i.e. $D(Y) \bmod 4$. Write $T(Y) = \sum_{n \le Y}\lceil d(n)/2\rceil$ and $A(Y) = \#\{(q,m) : q \text{ prime},\ qm^2 \le Y\}$. *Representation lemma (proved, $0$ failures for $Y \le 20000$):* $n = qm^2$ with $q$ prime has a representation iff exactly one exponent of $n$ is **odd**, and then it is unique, so $A(Y)$ counts those $n$. But $T$'s increment is odd iff exactly one exponent is $\equiv 1 \bmod 4$, or $n$ is a square with $d(n) \equiv 1 \bmod 4$ — section 136's "prime times square". The sets differ: **$T(Y) \equiv A(Y) \bmod 2$ fails for $10241$ of the $20000$ $Y$ below $20000$** ($D_{\rm half}$ against $A$: $9889$). *Corrected identity* ($0$ failures for $Y \le 20000$; held out: $0$ failures on $200$ random $Y$ in $[10^6, 2\cdot10^6]$), with $s = \lfloor\sqrt Y\rfloor$:
$$D_{\rm half}(Y) - T(Y) = \binom{s}{2}\ \ \text{(as integers)}, \qquad T(Y) \equiv A(Y) + B(Y) + S_4(Y) \pmod 2,$$
$B(Y) = \#\{n \le Y : n = p^{4k+3}m^2,\ p \nmid m\}$, $S_4(Y) = \#\{\text{squares } n \le Y : d(n) \equiv 1 \bmod 4\}$.

**2. The repair sits exactly on the wall.** In one line, $d(k^2) = \prod(2a_i+1) \equiv 3^{\#\{i\,:\,a_i \text{ odd}\}} \equiv 3^{\Omega(k)} \equiv \lambda(k) \pmod 4$, so
$$S_4(Y) = \tfrac12\bigl(s + L(s)\bigr), \qquad L = \text{Liouville summatory function},\ s = \lfloor\sqrt Y\rfloor,$$
verified exactly at five $Y$ up to $3\cdot10^6$ (**$0$ failures**), with $d(k^2) \equiv \lambda(k)$ checked for every $k \le 1732$ (**$0$ failures**) and $S_4(Y)/\sqrt Y = 0.490, 0.493, 0.4945, 0.4979$. So the parity of $D(Y) \bmod 4$ needs the parity of $L(\sqrt Y)$, whose best known cost is $(\sqrt Y)^{2/3} = \mathbf{Y^{1/3}}$ — the exponent the idea is trying to get under. The other correction is cheap: $B(Y) \asymp Y^{1/3}/\ln Y$ ($79$ at $Y = 20000$), needing $\pi$ only at $Y^{1/3}$, i.e. $Y^{2/9}$.

**3. Levelling (proved).** With a primitive of exponent $\theta$ for $\pi(x) \bmod 2$,
$$\sum_{m \le \sqrt Y}(Y/m^2)^{\theta} = \Theta\bigl(Y^{1/2}\bigr) \quad\text{for every fixed } \theta < \tfrac12,$$
constant $1/(1-2\theta)$, since $\theta + \tfrac12(1-2\theta) = \tfrac12$ identically: the per-term quality cancels against the range length. $Y^{1/2}\log Y$ at $\theta = 1/2$; $Y^\theta$ only for $\theta > 1/2$. So the method does not redistribute, it **levels**.

**4. Both balance points, in exact rationals.** Cap $m \le M = Y^u$; cost $Y^\theta M^{1-2\theta} + (Y/M^2)^{\varphi}$ with $\varphi$ the dual side's exponent ($\varphi = 1$ = sieve the primes $q \le Y/M^2$):
$$u = \frac{\varphi - \theta}{1 - 2\theta + 2\varphi}, \qquad \text{total exponent} = \frac{\varphi}{1 - 2\theta + 2\varphi}.$$

| variant | exponent | $\theta = 0$ | $1/4$ | $1/3$ | $2/5$ | $1/2$ |
|---|---|---|---|---|---|---|
| $m = 1$ term alone | $\theta$ | $0$ | $1/4$ | $1/3$ | $2/5$ | $1/2$ |
| symmetric split ($\varphi = \theta$) | $\boldsymbol\theta$ | $0$ | $1/4$ | $1/3$ | $2/5$ | $1/2$ |
| split, dual side sieved | $1/(3-2\theta)$ | $1/3$ | $2/5$ | $3/7$ | $5/11$ | $1/2$ |
| distinct-argument variant (item 6) | $(1+\theta)/3$ | $1/3$ | $5/12$ | $4/9$ | $7/15$ | $1/2$ |
| whole $m$-range, per term (item 3) | $1/2$ | $1/2$ | $1/2$ | $1/2$ | $1/2$ | $1/2$ |

At $\varphi = \theta$ the balanced total is **exactly $\theta$**: the balance point exists and the cost at it equals the input exponent, for every $\theta$ — the idea's own killer as an identity in the exponents rather than a slogan. And $1/(3-2\theta) > \theta$ exactly when $(2\theta-1)(\theta-1) < 0$, i.e. $\theta < 1/2$, with equality at $\theta = 1/2$ and $\theta = 1$. **The decomposition is therefore neutral at the only exponent we have (Polymath 4's $\theta = 1/2$) and strictly harmful for any better primitive — the overhead grows as the primitive improves ($Y^{2/21}$ at $\theta = 1/3$, $Y^{1/3}$ at $\theta = 0$). It cannot be the source of an improvement, only a consumer of one.**

**5. No mod-$2$ structure across $m$.** At $Y = 10^8$ ($7071$ terms) and at $20$ random $Y$ in $[0.9, 1.1]\cdot10^8$ (control against a $Y = 10^k$ artefact): bit mean $0.4927$ (controls $0.4902$–$0.4945$), no dyadic block of length $\ge 8$ constant, no congruence structure (means by $m \bmod 2, 3, 4, 6$ all $0.486$–$0.496$); held out at $Y = 10^{10}$ over $m \ge 32$, bit mean $0.4914$.

**6. The one real structure (unregistered, found while testing item 5).** The bits autocorrelate at $0.911, 0.885, 0.868$ (lags $1$–$3$) with $315$ runs against $3536$ expected — not arithmetic but **floor collapse**: $\lfloor Y/m^2\rfloor$ takes only
$$3\cdot2^{-2/3}\,Y^{1/3} = 1.88988\,Y^{1/3}$$
distinct values, because the distinct regime $m \le (2Y)^{1/3}$ and the collapsed regime (values $\le Y^{1/3}2^{-2/3}$, all hit) meet exactly there, $2^{1/3} + 2^{-2/3} = 3/2^{2/3}$. Measured distinct$/Y^{1/3} = 1.8858, 1.8890, 1.8896, 1.8898$ at $Y = 10^8 \ldots 10^{14}$ and $1.8896, 1.8898$ at two **random** $Y$. So the $m$-sum needs $\pi$ at $\asymp 1.89\,Y^{1/3}$ points, not $\sqrt Y$ — and $0.8431$ of them keep odd multiplicity at every scale, so there is no further mod-$2$ collapse. Both halves of this variant balance at $(1+\theta)/3$, still $> \theta$ for $\theta < 1/2$: the killer survives this variant too.

**7. The idea's clauses.** "The small-$m$ terms are full parity problems" **survives** ($m = 1$ is $\pi(Y)$, and no variant undercuts it). "The large-$m$ terms are counts over short ranges where the parity is cheap" **fails as a route**: individually cheap, collectively not — sieving the tail above $M$ costs $Y/M$, which is $Y^{1/2}$ only when $M = Y^{1/2}$, the whole range. The balance point does tell us something, and what it says is "exactly even".

**Registered clauses: 2 of 8 failed.** **P3** failed in its numeric form (measured exponent $0.539$, $0.530$ at $\theta = 1/3$ against the registered $0.50 \pm 0.01$) — the residual is exactly the registered constant, $\ln(1/(1-2\theta))/\ln Y = 0.03976$ predicted against $0.03946$ measured at $10^{12}$, and $0.02509$ against $0.02506$ at $\theta = 1/4$; the asymptotic claim stands and the clause was badly registered. **P7** failed in half (item 6), which is what produced the one new result. A third error was mine and the held-out run caught it: the hashed verdict stated the $S_4$ characterisation as "squarefree kernel", which is **wrong** ($377$ failures of $1414$); the corrected form — the number of primes with odd exponent, i.e. $\lambda(k)$ — has $0$ of $1414$. P1, P2, P4, P5, P6 and held-out P8 held with $0$ failures.

**Verdict.** Idea 42 is **disproved**, and the sharpest thing in it is the shape of the failure: the $m$-decomposition's cost is pinned at $\max(\theta, 1/2)$ term by term and at $\theta$ after balancing, so it is a *fixed point* of the project's own exponent — the same pattern Theorem D found for duality (section 303) and section 307 found for complexity reductions. Score **47**, unmoved.
