## 288. Idea 20 (the near-divisor correction): **disproved — the mechanism works, the count does not; and the lattice range covers exactly the degree that does not need it**

**The tolerance has to be renamed before the idea can be tested.** Idea 20 speaks of an
"$\varepsilon$-accurate harmonic sum", failing only where some $Y/x$ is within
$\varepsilon$ of an integer. Section 286 removed that reading: per-harmonic *precision*
is free, $\log(1/\varepsilon) = O(\log\log \ell)$. What an $M$-harmonic truncation limits
is *resolution* — the partial sum of $\psi$ at $u$ errs by
$O(\min(\ln M,\ 1/(M\|u\|)))$ — so the unreliable points are exactly those with
$\|P(t)\| \lesssim 1/M$ and **idea 20's $\varepsilon$ is $1/M$**. Everything below uses
that identification, on the pieces of section 286: $P(t) = Y(x_0^2 - x_0t + t^2)/x_0^3
= N_t/D$ with $t < \ell = (x_0^4/Y)^{1/3}$, every test in exact integers
($\|P(t)\| < a/b \iff b\min(r, D-r) < aD$, $r = N_t \bmod D$).

**1. The exceptional set has positive density, and is not a divisor set.** By
equidistribution $n_{\rm exc}(1/M) = \#\{t<\ell : \|P(t)\| < 1/M\} \sim 2\ell/M$. Pooled
ratios to $2\ell/M$ are 1.04–1.45 at $Y = 10^8$ (the shortest pieces), 1.04–1.18 at
$10^{10}$ and $10^{12}$, and at the held-out $Y = 10^{13}$

$$0.981,\quad 0.985,\quad 0.972,\quad 1.000 \qquad (M = 8, 16, 32, 64).$$

**2. Lemma E1 does not bound these points.** Over 90 random pieces at three scales the
number of *exact*-integer points is mean $0.000$, max $0$ — every piece zero — while
$n_{\rm exc}(1/\ln^2\ell)$ averages 20.0, 42.7, 120.4. The divisor set of section 240 is
generically **empty**; the near-divisor set has hundreds of points. So idea 20's claim
that "Lemma E1 already bounds their number by a divisor set" is false for every
$\varepsilon > 0$, and understates the count by a factor $\asymp \varepsilon\ell$. (Round
$x_0$ are adversarial here: $x_0 \mid Y$ gives up to 10 integer points, which is why this
clause was measured at random $x_0$.)

**3. The balance, which is the kill.** Charging $\ge 1$ unit per harmonic (section 286,
Prop 3) and **zero** per exceptional point,

$$\min_M\Bigl[M + n_{\rm exc}(1/M)\Bigr] \;=\; 2.51\,\ell^{0.5234} \;=\; 1.04\times 2\sqrt{2\ell}$$

on average (range 0.84–1.24 of $2\sqrt{2\ell}$), the minimum falling at
$M = 1.29\sqrt\ell$ (range 0.83–1.97); pooled with the held-out scale the exponent is
0.5121. **A perfect and entirely free locator still leaves $\Theta(\sqrt\ell)$ points.**
This is a *different* mechanism from section 286 item 4 — there the $\ell/M$ term was the
output size, here it is the near-divisor count — reaching the same exponent $1/2$, so the
two block the route independently.

**4. The mechanism itself is sound** (registered in advance, so the verdict would not
rest on it). Correcting every point with $\|P(t)\| < 2/M$ exactly does restore exactness,
at honest total cost

$$M + n_{\rm corr} = 4.17\,\sqrt\ell \quad (\text{range } 3.21\text{–}7.23),\qquad
\text{fitted exponent } 0.5132,$$

with $M \approx 2.25\sqrt\ell$ and $n_{\rm corr} \approx 1.92\sqrt\ell$. Idea 20 does what
it claims; it cannot cross $1/2$.

**5. The lattice range covers exactly the degree that does not need it.** At $x_0 \asymp
\sqrt Y$ the degree-$d$ piece has length $Y^{d/(2(d+1))}$, and

$$\frac{d}{2(d+1)} = \frac14 \iff d = 1,$$

with $\ell_1 = (x_0^3/Y)^{1/2} = Y^{1/4}$ *identically* at the band centre: the
Coppersmith–Howgrave-Graham range **is** the degree-1 Farey cell, exactly. The degree-2
piece — the only one the ladder needs — exceeds it by precisely $Y^{1/12}$: ratios 4.64,
6.81, 10.00 at $10^8, 10^{10}, 10^{12}$, fitted exponent $0.0833$ against
$1/12 = 0.0833$. So the idea's own stated killer is right, and sharply: the lattice
method reaches the pieces that are already handled by Euclid and falls short, by a power,
on the pieces that are not.

**6. The union over $N$ sinks it.** With $\delta = \varepsilon x_0 = x_0/M$ the route
needs the divisors of each of $2\delta + 1 \asymp 2x_0/M$ integers, so it breaks even
against $\ell$ only above $M^{\ast} = 2x_0/\ell \asymp 2Y^{1/6}$: measured
$43.1, 92.8, 200.0, 293.6$ at $Y = 10^8, 10^{10}, 10^{12}, 10^{13}$ — a power, far above
any polylog $M$.

**7. And it is unnecessary, which is a distinct verdict from false.** A multiple of $x$
lies within $\delta$ of $Y$ iff $(Y \bmod x) \le \delta$ or $x - (Y \bmod x) \le \delta$:
**one division per $x$** locates every exceptional point. Against brute force over all
$2\delta+1$ integers: 0 mismatches with 53 hits of 400 columns ($Y = 10^{10}$,
$\delta = 2000$) and 56 of 300 ($Y = 10^8$, $\delta = 400$). At our parameters the
elementary locator beats the lattice union by the factor of item 6, so idea 20 is *true
but useless* as well as insufficient.

**Failed clauses.** 3 of 8. C2 failed at $Y = 10^8$ for $M = 32, 64$ (1.386, 1.449 against
a registered $\le 1.35$); the other ten cells held, and the excess is in the direction of
*more* exceptional points, i.e. favourable to the verdict, so it is not evidence for it.
C8's exponent clause failed on the held-out run alone (0.3812 against [0.42, 0.58]) —
three points spanning a factor 2.1 in $\ell$ determine an exponent badly; pooled it is
0.5121 and the constant held (0.98–1.07 of $2\sqrt{2\ell}$). C3 held far *more* strongly
than registered: not the predicted factor 10 but an infinite one, no random piece having
an exact-integer point. C1, C4, C5, C6, C7 held at every scale. Two repairs to the test
itself are recorded in `gap/h245/NOTE.md`: the first version of item 4 was vacuous
(threshold $2/M > 1/2$ for $M \le 4$ makes every point exceptional) and the second
degenerate (the least stable $M$ corrects 80 % of the points at cost $\asymp\ell$); only
the third, which minimises the honest cost, tests anything.

**Recall.** Coppersmith (1996) / Howgrave-Graham (1997), divisors of $N$ in an interval
of length $\asymp N^{1/4}$ in $\mathrm{poly}(\log N)$: cited from memory, `references/`
holding only Bourgain–Watt and Li–Yang. Items 5 and 6 use that exponent; items 1–4 and 7
do not, and item 3 — the kill — uses nothing recalled.
