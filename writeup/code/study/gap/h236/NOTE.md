# h236 — idea 9, two-dimensional van der Corput: disproved in its own coordinates, priced in the surviving one

Registered 00:54 UTC 27 Dec 2026 (`PREDICTION.txt`, `REGISTERED.sha256` = 4088db5a…), runs 00:55–01:05 UTC.
Reference minimiser `../h210/safe.py` via `../h213/core.minim`; second implementation `../h224/mine.minim_mine`.
Scripts: `hess.py` (symbolic), `box.py` (the box and the derivatives), `eta.py` (band position).
Data: `b1e8.json`, `b1e10.json`, `b1e11.json` (held out), `b1e8_mine.json`, `b1e8_core20.json`, `eta1e10.json`.

## 1. What is being differentiated

Section 250 proved the phase is exactly linear in $u=\sqrt Y$, so there are no derivatives in $u$ to exploit:
idea 9 necessarily works at a **single $Y$**, differentiating in the Farey data. The square-root part of the
passage phase (250, and 252 Lemma 5 for the exact invariant) is
$$F \;=\; 2u\sqrt L, \qquad L = n + j/k, \qquad u = \sqrt Y .$$
Box: $x\in(X,2X]$ with $X=\lfloor\sqrt Y\rfloor/2$ (the top octave, where Theorem N is needed),
$n=\lfloor Y/x^2\rfloor$, $k$ the minimising denominator with the narrow cut $k>0.44\gamma_x^{-1/6}$,
$j=\mathrm{rint}(k\beta_x')\bmod k$.

## 2. The Hessian (symbolic, `hess.py`)

**(a) Idea 9's own coordinates fail identically.** In $(n,v)$ with $v=j/k$ — the "directions $(n,1/k)$" the
idea names — $F=2u\sqrt{n+v}$ is a function of $n+v$ **alone**, so
$$\mathrm{Hess} = -\frac{u}{2L^{3/2}}\begin{pmatrix}1&1\\1&1\end{pmatrix}, \qquad \det \equiv 0, \quad \mathrm{rank}=1 .$$
sympy returns $0$ and rank $1$ symbolically. **Idea 9's premise is false in the coordinates it states.**

**(b) The surviving frame.** In $(n,k)$ at fixed $j$ the Hessian is non-degenerate:
$$\det\mathrm{Hess} \;=\; -\,\frac{u^2 j}{k^3L^2} \qquad\text{(residual against sympy: }0\text{)} .$$
With the Lemma 5 twist carried as its smooth surrogate $x_{\rm mid}=u/\sqrt L$ the determinant stays non-zero,
$-3j^2u^2(2j+kn)/(4k(j+kn)^4)$, so degeneracy is not an artefact of dropping the twist.

**(c) The one-dimensional derivatives in $k$**, exactly as registered:
$$F' = -\frac{uj}{k^2\sqrt L}, \qquad F'' = \frac{2uj}{k^3\sqrt L} - \frac{uj^2}{2k^4L^{3/2}} .$$

## 3. The box, measured (`box.py`; random $Y$ on a 20 % window, se over $Y$)

| $Y$ | $n_Y$ | passages $P$ | distinct $n$ | distinct $k$ | $\mathrm{med}\,|F''|$ | $\Pr(|F''|\ge1)$ | $\mathrm{med}\,|F''|/j$ | $\mathrm{med}\,|\det|/\sqrt Y$ |
|---|---|---|---|---|---|---|---|---|
| $10^8$  | 60 | 233 | **4.00 ± 0.04** (max 4) | 19.5 ± 0.11 | 59.75 | **1.000** | 13.72 | 9.98 |
| $10^{10}$ | 40 | 1102 | **4.00 ± 0.00** (max 4) | 44.0 ± 0.15 | 133.16 | **1.000** | 14.06 | 22.13 |
| $10^{11}$ (held out) | 25 | 2401 | **4.00 ± 0.04** (max 4) | 66.0 ± 0.23 | 193.95 | **1.000** | 14.02 | 32.93 |

Two implementations, same 20 $Y$ at $10^8$: every statistic agrees to the printed digit
(`b1e8_mine.json` vs `b1e8_core20.json`; $P=231.65$, distinct $n=3.95$, distinct $k=19.2$,
$|F''|/j=13.4950$, $|\det|/\sqrt Y=9.9414$ in both). No passage has $j=0$ at any scale.

**The $n$-side is $4$ by arithmetic, at every $Y$.** For $x\in(X,2X]$ with $X\approx\sqrt Y/2$,
$n=\lfloor Y/x^2\rfloor$ runs from $1$ at $x\approx\sqrt Y$ to $4$ at $x\approx\sqrt Y/2$: the block is one
octave, so the $n$-range is $\{1,2,3,4\}$ independently of $Y$. Measured median $4$ with zero or near-zero
standard error at all three scales. The $k$-side is $\asymp 0.8\,K_0$ ($19.5/24.66$, $44.0/53.13$, $66.0/77.96$).
**So the box is $4\times\Theta(Y^{1/6})$: thin in $n$, not in $k$ — the directive's guess was backwards.**

**Why the $1/\ell$-style constant $14$ is scale-free.** $|F''|/j = 2u/(k^3\sqrt L) - \ldots$, and the minimising
$k$ sits at $\asymp Y^{1/6}/2.2$, so $k^3\asymp u/10$ and the ratio is independent of $Y$: measured
$13.72, 14.06, 14.02$ across three decades.

## 4. Band position (`eta.py`, $Y=10^{10}$, 12 random $Y$ each)

| $\eta$ | $X$ | distinct $n$ (median ± se, max) | $3Y/4X^2$ | $P$ | $\mathrm{med}\,|F''|$ |
|---|---|---|---|---|---|
| 0.50 | 50 000 | 4.00 ± 0.00 (4) | 3.00 | 1102 | 132.4 |
| 0.46 | 39 810 | 6.00 ± 0.13 (7) | 4.73 | 1074 | 180.3 |
| 0.42 | 15 848 | 33.50 ± 0.48 (37) | 29.86 | 986 | 448.6 |
| 0.38 | 6 309 | 205.00 ± 2.76 (224) | 188.43 | 1160 | 573.0 |

The derived $n$-range $3Y/(4X^2)=Y^{1-2\eta}$ tracks the measurement to $10$–$30$ %. **Off the top the box does
become two-dimensional — and $|F''|$ grows with it**, from $132$ at $\eta=1/2$ to $449$ at $\eta=0.42$: the
derivative condition degrades exactly where the box improves, and Theorem N is needed at the top.

## 5. Why this closes idea 9

1. **Its own coordinates are degenerate**: $\det\equiv0$, §2(a).
2. **The non-degenerate frame is too non-degenerate**: $|\det| = u^2j/(k^3L^2) \asymp jY^{1/2} \asymp Y^{2/3}$
   (measured $|\det|/\sqrt Y$ rising like $Y^{1/6}$: $9.98, 22.13, 32.93$ over three decades). A Hessian this
   large is the many-stationary-points regime, where the method *is* Poisson summation — already priced in
   section 254: the dual height is $1.5Y^{1/3}$ with $O(1)$ dual terms, and Poisson in $j$ undoes the $x$-sum.
3. **With $M=4$ a two-dimensional method cannot beat the one-dimensional one.** $\bigl|\sum_n\sum_k\bigr| \le
   \sum_n\bigl|\sum_k\bigr| \le 4\max_n\bigl|\sum_k\bigr|$, so cancellation between the four $n$-values is worth
   at most a factor $4$ and cannot change an exponent. This needs no exponent-pair literature.
4. **The one-dimensional test in $k$ is trivial.** Van der Corput's second-derivative test gives
   $K\lambda_2^{1/2}+\lambda_2^{-1/2}$, which is $\ge K$ once $\lambda_2\ge1$; here $\lambda_2 = |F''| \approx 14j
   \ge 14$ at **every** passage at every scale. The $k$-direction joins the $j$-direction, which section 252
   item 6 measured dead.

**Required versus ours.** A two-dimensional exponent pair needs both sides long (a gain that is a power of
each side) and $\lambda_2\ll1$. Ours: $M=4$ fixed by the octave, $\lambda_2\ge14$. The two gaps are
"$4$ versus a power of $Y$" and "a factor $\ge14$ in $\lambda_2$".

**What would have to break.** (i) *One octave at a time* — the whole band gives $M\ll\log Y$ octaves, section
250's logarithm again, and §4 shows $\lambda_2$ worsens as $M$ grows, so the trade is negative. (ii) *The
smooth square-root phase alone* — §2(b) shows the Lemma 5 twist does not restore degeneracy, so there is
nothing to gain there either. (iii) *The triangle inequality in $n$* — a method that exploited the four
$n$-values jointly would still be capped at a factor $4$.

## 6. Registered scoring, including my own failures

- **P1 holds exactly** (det $\equiv0$, rank $1$, symbolic).
- **P2**: the formula holds exactly, and $|\det|/\sqrt Y\in[0.05,50]$ at both scales as registered; its growth
  clause **fails marginally** — measured factor $22.13/9.98\cdot10 = 22.1$ against my $[5,20]$, because
  $\det\asymp jY^{1/2}$ with $j\asymp Y^{1/6}$ gives $\times21.5$, which I should have registered.
- **P3 holds in full** (distinct $n\le5$ at every sampled $Y$, fraction $1.00$; distinct $k\ge5$ at $10^8$ and
  $\ge12$ at $10^{10}$).
- **P4 fails three clauses.** The $j$-classes are far richer than I guessed: median class size $11$ at $10^8$
  (registered $\le6$) and $24$ at $10^{10}$ ($\le12$), with $42$ distinct $(n,k)$ pairs in the modal class
  ($\le10$). Only the share clause holds ($0.228$, $0.113$ against $\le0.35$). **So there *is* a sub-box at
  fixed $j$** — the verdict rests on P3 and P5, not on P4, and I note that P4 was the clause arguing in my
  own favour.
- **P5 holds in full and strongly**: $|F''|\ge1$ for $100$ % of passages at all three scales, median $59.8$,
  $133.2$, $194.0$; $|F'|\ge Y^{1/6}$ for $100$ %.
- **P6 (held out at $10^{11}$): two of five clauses hold.** Distinct $n = 4$ (never above 5) ✓ and
  $\Pr(|F''|\ge1)=1.000$ against $0.85\pm0.12$ ✓. Failed: median distinct $k = 66$ against $25\pm12$;
  median $|\det|/\sqrt Y = 32.93$ against $1.0\pm0.9$ (I registered a constant for a quantity that grows like
  $Y^{1/6}$); largest $j$-class share $0.0838$ against $0.25\pm0.12$. All three failures are mis-set bars on
  the $k$-side, none touches the $n$-side on which the verdict turns.
- Scruffy detail, recorded: `eta.py` imports `box.py`, whose module-level `main()` runs once on import, so
  `eta1e10.json`'s run is preceded by a stray $10^{10}$ summary in the log. Harmless; the numbers in the
  table come from `eta.py`'s own loop.

## 7. Out of scope, one line

At $\eta\approx0.38$–$0.42$ the $(n,k)$ box is genuinely two-dimensional ($33\times44$ and $205\times\ldots$).
If any statement about the *lower* band ever needs an exponential-sum bound there, this is the one place in
the chain where two-dimensional machinery has a box to work on — but $\lambda_2 = 449$–$573$ there, so it
would need the Poisson route of 254, not van der Corput.
