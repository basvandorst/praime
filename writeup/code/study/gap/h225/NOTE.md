# h225 — point 49: what a *sublinear* primitive actually buys, and the sub-piece locator

Registered `PREDICTION.txt` 23:01:18 UTC 26 Dec 2026 (sha in `REGISTERED.sha256`), before any run.
Scripts: `ladder.py` (corrected ladder sum), `locate.py` / `locate2.py` (sub-piece locator),
`cost.py` (cost model of the sub-piece method), `verify.py` (independent re-derivation).
Data: `ladder.json`, `locate.json`, `locate2.json`, `cost.json`, `verify.json`.

## 1. Theorem L of section 266 is false for $c > 1/(d+2)$ — the threshold is not $c<1$

Section 266 states: the ladder balances at $z=Y^{1/(d+2)}$ for **every** per-piece primitive cost
$\ell^{c}$ with $c<1$, so 49 needs only a *sublinear* primitive. Its script charges every piece the
length of the **shortest** piece — `gap/h223/theory.py` line 10 reads
`ell = (z**(d+2)/Y)**(1/(d+1))  # ell_d at x ~ z`, and the total is `pieces * ell**c`. Pieces at
larger $x$ are longer ($\ell_d(x)=(x^{d+2}/Y)^{1/(d+1)}$ grows from $1$ at $x=z$ to $Y^{1/3}$ at
$x=\sqrt Y$ when $d=2$), and they cost more.

Charging each piece its own length:

$$T(z)=\int_z^{\sqrt Y}\ell_d(x)^{c-1}\,dx+z=Y^{\frac{1-c}{d+1}}\int_z^{\sqrt Y}x^{-a}\,dx+z,
\qquad a=\frac{(d+2)(1-c)}{d+1}.$$

* $a>1\iff c<\dfrac1{d+2}$: **bottom-dominated**, $T\asymp Y^{(1-c)/(d+1)}z^{1-a}+z$, balancing at
  $z=Y^{1/(d+2)}$ — Theorem L's conclusion, valid exactly in this regime.
* $a<1\iff c>\dfrac1{d+2}$: **top-dominated**, $T\asymp Y^{(1-c)/(d+1)}(\sqrt Y)^{1-a}
  =Y^{\frac12-\frac{d(1-c)}{2(d+1)}}=Y^{\frac{1+cd}{2(d+1)}}$, *independent of $z$* — no balance, and
  the ladder gains nothing.

At $d=2$: exponent $1/4$ for $c<1/4$, $1/3$ at $c=1/2$, $5/12$ at $c=3/4$, $\to1/2$ as $c\to1$.
At $d=1$, $c=1/2$ gives $3/8$ — a sublinear-but-not-good-enough primitive makes the *linear* ladder
worse than Euclid's exact one.

**Numeric band sum** (`ladder.py`, pieces walked from $z$ to $\sqrt Y$, $Y=10^8\ldots10^{24}$):
fitted exponents $0.2515$ ($c=0$), $0.2702$ ($c=1/4$, the critical case with its logarithm),
$0.3346$ ($c=1/2$), $0.4167$ ($c=3/4$) against the predicted $1/4,\,1/4,\,1/3,\,5/12$. The total is
$z$-independent at $c=1/2$ ($6.267\cdot10^5$ at both $z=Y^{0.20}$ and $Y^{0.25}$, $Y=10^{16}$) and
$z$-sensitive at $c=0$ ($3.861\cdot10^4$ vs $7.794\cdot10^4$ at $z=Y^{0.30}$) — top- versus
bottom-domination, directly visible.

**The diagnostic** (`verify.py` V3): h223's charge-at-$z$ model returns exponent $0.2536$ for
$c=0,\ 1/4,\ 1/2,\ 3/4$ alike — it cannot see $c$ at all, because $\ell(z)\approx1$. Charging each
piece its own length gives $0.2536,\ 0.2752,\ 0.3363,\ 0.4165$. That insensitivity is the whole of
Theorem L's "independent of $c$".

## 2. Attack (ii), the sub-piece method: it works, and $c=1/2$

On a sub-piece of length $\ell'$ the quadratic part of $P$ moves by $A\ell'^2$ ($A=Y/x^3$), so with
$\ell'=(AM)^{-1/2}$ the sub-problem is linear to tolerance $1/M$ and its near-integer points are the
three-distance points of one slope — the polylog Euclid primitive the $d=1$ rung already uses. Cost

$$\mathrm{cost}(M)=\underbrace{M}_{\text{harmonics}}+\underbrace{\ell/M}_{\text{corrections}}
+\underbrace{\ell\sqrt{AM}}_{\ell/\ell'\ \text{sub-pieces}} .$$

At the top $x=\sqrt Y$, $d=2$: $\ell=Y^{1/3}$, $\ell\sqrt A=Y^{1/12}$, the three terms coincide at
$M=Y^{1/6}$ and the per-piece cost is $\ell^{1/2}$. Measured (`cost.py`, $Y=10^8\ldots10^{32}$):
per-piece exponent in $\ell$ **$0.5000$**, in $Y$ $0.1667$, and $\mathrm{cost}/\ell^{1/2}=2.9444$
flat to four decimals across **24 orders of magnitude**. So $c=1/2$: a genuine improvement on
scanning ($c=1$), and P2 holds exactly.

## 3. But the assembled $d=2$ rung costs $Y^{1/3}\ln Y$ — the profile is flat

Write $x=Y^\theta$, $\theta\in[1/4,1/2]$. Then $\ell=Y^{(4\theta-1)/3}$, $A=Y^{1-3\theta}$,
$\ell\sqrt A=Y^{(1-\theta)/6}$. Minimising the three exponents gives $M=Y^{(3\theta-1)/3}$ and

$$\text{per-piece cost}=Y^{\theta/3},\qquad \text{piece count}=Y^{(1-\theta)/3},
\qquad \text{product}=Y^{1/3}\ \text{at \emph{every} }\theta .$$

`verify.py` V1 reproduces the per-piece exponent $\theta/3$ with max error $0.0000$ over
$\theta=0.26\ldots0.50$, and V2 gives the contribution $1/3$ at every scale to six decimals. A flat
profile means the band total is $Y^{1/3}$ times the number of scales:

| $Y$ | total | $/Y^{1/3}$ | $/(Y^{1/3}\ln Y)$ |
|---|---|---|---|
| $10^{8}$ | $5183$ | $11.17$ | $0.6062$ |
| $10^{12}$ | $1.606\cdot10^{5}$ | $16.06$ | $0.5811$ |
| $10^{18}$ | $2.548\cdot10^{7}$ | $25.48$ | $0.6147$ |

$0.595\,Y^{1/3}\ln Y$, spread $5.6$ %, and the exponent of $\text{total}/\ln Y$ is $0.3341$ against
$1/3$. The raw fit $0.3690$ is $1/3$ plus the logarithm, not a different power.

**So the sub-piece method lands the $d=2$ rung at $Y^{1/3}\ln Y$ — a logarithm *worse* than the
$d=1$ ladder it was meant to beat.** Consistent with §1: the rung needs $c<1/4$, and $c=1/2$ is not
close. No point.

## 4. The locator implementation is incomplete — stated plainly

`locate2.py` implements the sub-piece enumerator (convergent records of the slope, Ostrowski greedy
to a first solution, three-distance walk with gaps $\{Q_{k-1},Q_k,Q_{k-1}+Q_k\}$ per Slater). Against
integer brute force on nine real ladder pieces ($Y=10^8,10^{10},10^{12}$, $x_0/\sqrt Y=0.5,0.7,1.0$)
it returns a superset of the true set with **$0$–$10$ % of the true points missed** (0 misses on 3 of
9 pieces), at $\mathrm{ops}/N$ falling $1.01\to0.29$ — the sublinear trend, but not a correct
algorithm. Cause, identified not fixed: the Ostrowski greedy can stall at a local minimum of $|v|$
above the window while a solution exists in the sub-piece; a complete first-solution step needs the
minimum-of-$(ai+b)\bmod m$ recursion, which I did not ship rather than ship half-right.

Consequences for the registered predictions: **P3 fails** (it predicted zero misses), and **P4's
exactness clause is not verified here** — h223's end-to-end exactness at $M=4\sqrt N$ stands on
h223's own scan-based locator, unaffected by this. The $c=1/2$ of §2 therefore rests on the verified
sub-piece *count* plus the established polylog linear primitive, not on my enumerator; that is a
weaker footing than a running algorithm and is marked **derived, not executed**.

Two earlier bugs of mine, recorded: `locate.py`'s convergent recursion admitted $Q=0$ (a zero-length
walk step — an infinite loop, killed after 3 min), and its gap set omitted $Q_{k-1}$, which Slater's
theorem requires.

## 5. Registered scoring, strictly

* **P1 holds and is the finding** — threshold $c<1/(d+2)$, numerics as predicted, plus the
  charge-at-$z$ diagnostic ($0.2536$ for every $c$), which I had not anticipated.
* **P2 holds exactly** — per-piece exponent in $\ell$ is $0.5000$, ratio $2.9444$ flat over 24 decades.
* **P3 fails** — my locator misses $0$–$10$ % of the true points; see §4.
* **P4 holds in substance, with a logarithm I did not predict** — the rung is $0.595\,Y^{1/3}\ln Y$
  (exponent of total$/\ln Y$ equal to $0.3341$ against the registered $0.333\pm0.03$), not $Y^{1/4}$;
  but the raw exponent is $0.369$, outside my band, because I predicted no log.
* **P5 holds** — no batch method found; stated as the next object below.

## 6. What would close it

The rung needs per-piece $c<1/4$, i.e. the near-integer points of a length-$\ell$ quadratic piece in
$\ell^{1/4-\varepsilon}$. The structure to exploit is the one the sub-piece method throws away: the
slopes of consecutive sub-pieces form an arithmetic progression with common difference $2A\ell'$, so
their continued fractions nearly agree, and the $\ell/\ell'$ linear problems are a *batch* of
near-identical ones rather than $\ell/\ell'$ independent ones. A batch three-distance decision over
$m$ slopes in $o(m)$ polylog is exactly idea 33 of `IDEAS_50_26DEC.md` one level down, and it is now
the single quantitative requirement for the $d=2$ rung: it must buy a factor $\ell^{1/4}$.
