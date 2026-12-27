# h241 — idea 15: a conditional 48 under a named standard hypothesis

27 Dec 2026, 11:37–12:10 UTC. Predictions registered 11:52 UTC in
[`PREDICTION.txt`](PREDICTION.txt), hash in [`REGISTERED.sha256`](REGISTERED.sha256),
before the only run. Scripts [`norms.py`](norms.py) (first pass, degenerate — see P1),
[`norms2.py`](norms2.py), data [`norms2.json`](norms2.json).

**Verdict.** No chain from a recognised hypothesis completes, and the reason is not
a shortage of strength in the hypotheses: it is that every one of them bounds the
*wrong variable*. Three of the four candidates die in one line each by a
classification (Proposition 1 below); the fourth, exponent pairs beyond the known
region, attaches to the $j$-sum and is worth a factor $1.42$, because square-root
cancellation in $j$ — more than any exponent pair gives — still returns
$0.45\,\mu_{\rm block}$, flat to three digits over four decades. The whole deficit
is the $k$-sum.

## 1. The pointwise blindness proposition (proved)

Section 250 proves that a *mean value* using the weights only through $|w_\theta|$
holds only for $p \le p^{\ast} \to 3$. At a single $Y$ the statement is sharper and
exact.

**Proposition 1.** Fix $u_0 \in \mathbb R$, frequencies $(\nu_\theta)$ and magnitudes
$(r_\theta)$, $r_\theta \ge 0$. Let $B$ be any bound with
$$\Bigl|\sum_\theta w_\theta\,e(\nu_\theta u_0)\Bigr| \;\le\; B\bigl((|w_\theta|)_\theta\bigr)$$
for every complex $(w_\theta)$ with $|w_\theta| = r_\theta$. Then
$B((r_\theta)) \ge \sum_\theta r_\theta$.

*Proof.* Take $w_\theta = r_\theta\,e(-\nu_\theta u_0)$. Every term becomes
$r_\theta$ and the sum is $\sum_\theta r_\theta$. $\square$

So **pointwise, a coefficient-blind estimate is exactly the triangle inequality** —
no $\varepsilon$, no logarithm, constant $1$. Section 250's Proposition 1 is the
averaged shadow of this; in the pointwise problem, which is what 48 is, the
conclusion is total rather than a cap at $p^{\ast} = 3$. Cauchy–Schwarz is the
visible special case: $\|w\|_2\sqrt N \ge \|w\|_1$ always, with equality iff $|w|$
is flat.

**Definition (extrinsic).** Call a hypothesis *extrinsic* if it asserts a uniform
bound on a family of linear sums whose coefficients do not depend on $Y$ — a
Dirichlet series with fixed arithmetic coefficients, a family of complete or
incomplete character sums, an $L$-function bound.

**Corollary 1.** An extrinsic hypothesis can be applied to $C_{\rm nar}$ only after
the $Y$-dependent weights $w_{m,k}(j;n)$ are separated from the phases — by the
triangle inequality, by Cauchy–Schwarz, or by expanding $w$ in a basis and summing
the coefficients outside. In each case the resulting bound is a function of
$(|w_\theta|)$ alone, so by Proposition 1 it is at best the trivial bound. $\square$

This is what disposes of the candidates, not a defect in any of them.

## 2. The four candidates

**(H1) Lindelöf for the Estermann zeta $D(s, a/q)$ uniformly in $q$** (RECALL:
$D(s,a/q) = \sum_{n\ge1}d(n)e(na/q)n^{-s}$; references/ holds only Bourgain–Watt
and Li–Yang, so every attribution in this section is recall, not a checked source).
Extrinsic: its coefficients are $d(n)$, fixed. **Dead by Corollary 1.** Independently,
there is no proved reduction attaching it: $C_{\rm nar}$ is not a divisor-weighted
sum. Its phases $2m\sqrt{Y(nk+j)/k}$ are Voronoi-type, which is the *analogy* of
Section 4.4 of `THEOREM_N_26DEC.md`, not an identity — the sampling is at Farey
points with geometric weights, and no $d(n)$ appears anywhere in the chain.

**(H2) Square-root cancellation for short sums of Kloosterman fractions.**
Extrinsic, so dead by Corollary 1; but it also fails to attach, and the reason is
worth recording because Section 4.4's version of it is incomplete. Section 4.4 says
"no multiplicative inverse appears". That is true as the sum stands, but an inverse
*does* appear under the one reindexing that makes the weight smooth: $w_{m,k}$
depends on $j$ only through $mj \bmod k$, so setting $j' = mj \bmod k$ turns the
weight into a function of $\|j'/k\|$ and the phase into
$2m\sqrt{Y(nk + \overline m j')/k}$ with $\overline m\,m \equiv 1 \pmod k$.
**But $\overline m = 1$ when $m = 1$**, and the $m = \pm1$ line carries $0.35$ and
$0.16$ of $\sum B^2$ (section 4.2 of `THEOREM_N_26DEC.md`, registered), a positive
share, so it must be bounded on its own and there the inverse is absent. Kloosterman
structure exists only in the higher harmonics, which are not the obstruction.

**(H3) An exponent pair beyond the known region.** This one *attaches*, and
Section 4.4's reason for dismissing it is wrong. See §3.

**(H4) A Hooley-type $R^{\ast}$ bound.** I am not confident which statement this
names — Hooley's $\Delta$-function, or the $R^{\ast}(x)$ of the Barban–Davenport–
Halberstam variance (both RECALL, and I would not state either). It does not matter
for the verdict: every statement of that family bounds sums with fixed arithmetic
coefficients ($d(n)$, $\Lambda(n)$, or a divisor-like weight), hence is extrinsic,
hence **dead by Corollary 1**. Disposing of a hypothesis by its *shape* rather than
its content is the only honest move available without the sources, and it is
sufficient here.

## 3. Exponent pairs: the correction, and the budget that kills them anyway

**Correction to Section 4.4, third bullet, of `THEOREM_N_26DEC.md`.** It states:
"Exponent pairs need $g' \le$ length: $g' \approx Y^{1/3} \gg Y^{1/6}$; any pair
$(p,q)$ gives $(g')^pk^q \ge k^{p+q} \ge k$." The last inequality needs
$p + q \ge 1$, which is false for most pairs: $(1/6, 2/3)$ has $p+q = 5/6$ and the
conjectural pair $(\varepsilon, 1/2+\varepsilon)$ has $p+q = 1/2$. The correct
accounting is as follows. **The bound compared against is that of the unweighted
$j$-sum at one $(m,k,n)$: its length $\varphi(k) \asymp k \asymp Y^{1/6}$ at the top
of the band — not the $Y^{1/3}$ of the whole narrow sum.** With $M = k$ and
$F \asymp m\sqrt Y$ (Section 4.4's own $g^{(d)}k^d \asymp m\sqrt Y$),
$$(F/M)^pM^q = (m\sqrt Y/k)^pk^q = Y^{p/3 + q/6}\ \text{ at } k \asymp Y^{1/6},
\qquad \text{below } Y^{1/6} \iff 2p + q < 1.$$

| pair | $2p+q$ | bound | against trivial $Y^{1/6}$ |
|---|---|---|---|
| $(0,1)$ | $1$ | $Y^{1/6}$ | equal (it *is* trivial) |
| $(1/2,1/2)$ | $3/2$ | $Y^{1/4}$ | **worse** by $Y^{1/12}$ |
| $(1/6,2/3)$ | $1$ | $Y^{1/6}$ | exactly trivial |
| $A(1/6,2/3) = (1/14,11/14)$ | $13/14$ | $Y^{13/84}$ | **beats** it, saving $Y^{1/84}$ |
| $A(1/14,11/14) = (1/30,13/15)$ | $14/15$ | $Y^{7/45}$ | beats it, saving $Y^{1/90}$ |
| conjectural $(\varepsilon,1/2+\varepsilon)$ | $1/2$ | $Y^{1/12}$ | $= k^{1/2}$, square root |

The $Y^{1/4}$ of $(1/2,1/2)$ reproduces Section 4.4's own second-derivative figure, a
consistency check. **So exponent pairs are not inapplicable — they apply, and a known
pair, the $A$-process image of $(1/6,2/3)$, already saves $Y^{1/84}$ in the unweighted
$j$-sum** ($A$ itself is RECALL; the arithmetic above is mine). The reason they do not
rescue Theorem N is *not* the phase: the pair bounds the **unweighted** sum, and our
weight must be removed first, which is not
possible for less than a factor $k$: Abel costs
$\max_j|G_1| + \mathrm{Var}_jG_1 \asymp k$, so the route gives
$k\cdot k^{1-\delta} = k^{2-\delta}$ against the weighted trivial bound
$\sum_j^{\ast}|G_1| \asymp c_2k\ln k$ — **worse by nearly a full power of $k$**.
Splitting into the $\approx \ell \bmod k$ humps of the Dirichlet kernel leaves the
pair acting on sums of length $k/(\ell \bmod k)$, which gives almost nothing. The
obstruction is the weight's concentration (Lemma W, $\ell^1 \approx \ell^2\ln k$),
and §4's budget is untouched by any of this: it already grants *perfect* square-root
cancellation in the weighted sum, which is more than any pair delivers.

## 4. The budget: $j$ is worth $1.42$, and the deficit is all in $k$

Write $\Xi_k = \sum_{j \bmod k}^{\ast}G_1(j)\,e(c_0(k,n,j))$, the $m=1$ line at one
$k$. Square-root cancellation in $j$ means $|\Xi_k| \approx \bigl(\sum_j^{\ast}
|G_1(j)|^2\bigr)^{1/2} =: c_2(k,\ell)\,k$, and the registered random-regime test of
Section 4.2 measured exactly that (median ratio $0.84$ and $1.02$). Summing over the
narrow range with the triangle inequality in $k$:
$$\sum_{k_1 < k \le K_0}c_2\,k \;=\; \frac{c_2}{2}\bigl(K_0^2 - k_1^2\bigr),
\qquad K_0 = 1.1447\,Y^{1/6},\quad k_1 = 0.44\,Y^{1/12}.$$
With $c_2 = 0.332$ measured at the true geometry ($\ell = \lceil 0.88Y^{1/3}/k\rfloor$,
$k$ at $k_1$, $\sqrt{k_1K_0}$ and $K_0$; [`norms2.json`](norms2.json)):

| $Y$ | $K_0$ | $k_1$ | $\sum_k c_2k$ | in $Y^{1/3}$ | in $\mu_{\rm block}$ |
|---|---|---|---|---|---|
| $10^8$ | $24.66$ | $2.04$ | $100.2$ | $0.2159$ | $0.450$ |
| $10^{10}$ | $53.13$ | $3.00$ | $467.0$ | $0.2167$ | $0.452$ |
| $10^{12}$ | $114.47$ | $4.40$ | $2171.1$ | $0.2171$ | $0.452$ |

Against the measured trivial bound for the narrow part,
$\sum|B|/\mu_{\rm block} = 0.62$–$0.64$ (section 4.2), perfect square-root
cancellation in $j$ buys a factor $0.64/0.45 = 1.42$ and nothing else: the result is
still $\Theta(Y^{1/3})$, flat to three digits across four decades. **Theorem N cannot
be reached by any hypothesis about the $j$-sum, however strong.** The required
saving lies entirely in the sum over $k$, where (my computation, from Section 4.4's
$kc_0 = \{2\sqrt{Yk(nk+j)}\}$) the phase is nearly linear in $k$ — the two leading
terms of $\partial_k^2\sqrt{nk^2+jk}$ cancel, leaving
$\partial_k^2 g \asymp \sqrt Y\,j^2/(n^{3/2}k^3) \asymp Y^{1/3}$ at $j \asymp k$,
so the second-derivative test in $k$ gives $K_0\sqrt{g''} \approx Y^{1/3}$, worse
than the trivial $K_0$: the random regime again, in the one variable that matters.

## 5. Lemma W (the weight's two extremes; proved, and it explains a failed
prediction of section 4.2)

Let $G(j) = \sum_{x=1}^{\ell}e(-jx/k)$ with $(j,k)=1$, $k>1$.

1. If $\ell \equiv 0 \pmod k$ then $G(j) = 0$ for every such $j$. *Proof:* the
   terms split into complete periods of the nontrivial character $x \mapsto e(-jx/k)$,
   each summing to zero.
2. If $\ell \equiv 1 \pmod k$ then $|G(j)| = 1$ for every such $j$, so the weight is
   **exactly flat** and $\ell^1/\ell^2 = \sqrt{\varphi(k)}$ exactly. *Proof:* complete
   periods vanish and one term of modulus $1$ remains.

Checked to machine precision: max $|G| = 1.6\cdot10^{-14}$, $8.1\cdot10^{-14}$,
$2.1\cdot10^{-11}$ at $(k,\ell) = (7,21), (11,33), (211,633)$; $|G| \equiv 1.000000$
and $\ell^1/\ell^2 = 2.4495, 3.1623, 14.4914$ against $\sqrt{\varphi(k)} = 2.4495,
3.1623, 14.4914$ at $(7,15), (11,23), (211,423)$. Consequently $c_2$ depends on
$\ell \bmod k$, not on $\ell$: it runs from $\varphi(k)^{1/2}/k \approx k^{-1/2}$
(flat weight) to $\approx 0.48$ (generic), a factor $3.5$ across the generic range at
$k = 211$. This is the mechanism behind section 4.2's failed prediction that the
first harmonic dominates: a narrow passage is close to a whole number of periods of
$j/k$, where $G_1$ is small by part 1, and the harmonics with
$\|mj/k\| \lesssim 1/|I|$ carry the sum.

## 6. The weakest sufficient hypothesis, and the circularity test

**Circularity test used.** A hypothesis is a restatement if its instances, at our
parameter values, are in bijection with the sums we are trying to bound — i.e. if it
has no free parameter that ranges beyond what $Y$ already ranges over, and no proved
reduction carries independent instances into ours. A hypothesis is genuine if it is
quantified over a family (all $q$, all $t$, all characters, all smooth $f$ in a
class) of which our sum is one specialisation reached by a proved reduction.

**Hypothesis K (what would complete the chain).** For some $\delta > 0$, for every
integer $Y$, every block with $\eta > 0$ and every $m \ne 0$,
$$\Bigl|\sum_{k_1 < k \le K_0}\ \sum_{j \bmod k}^{\ast}\ \sum_n w_{m,k}(j;n)\,
e\bigl(2m\sqrt{Y(nk+j)/k}\bigr)\Bigr| \;\ll\; |m|^{-\delta}\,Y^{1/3-\delta}.$$

**Proposition 2.** Hypothesis K implies Theorem N, hence (with Theorem K below
$\eta = 1/27$, and the inputs of Theorem R) $V(Y) = \mu(Y)(1+o(1))$ at every integer
$Y$ and so at every prime — the statement called 48. *Proof:* sum the display over
$m \ne 0$ against $1/(2\pi|m|)$, which converges by the $|m|^{-\delta}$, and apply
Proposition 4.2 and Theorem R. $\square$

That is an honest implication and a worthless hypothesis: by the test above it is a
restatement — its instances *are* our sums, and no recognised family reduces to it.
**The literature does not call it standard; it does not call it anything.** What §4
adds is that the only non-circular version worth stating is the one-variable form:
*cancellation in $k$ of the blocks $\Xi_k$, each of size $\asymp c_2k$ and of
measured square-root size in $j$.* Conditional on the $j$-side behaviour that is
measured but not proved, Theorem N on the top of the band is equivalent to a saving
in a single smooth variable $k$ whose phase $2\sqrt{Yk(nk+j)}$ is nearly linear. That
is a reduction from three variables to one, and it is what this section leaves
behind.

## 7. Registered clauses: what failed

- **P1 failed twice.** First pass [`norms.py`](norms.py): I set $\ell$ to exact
  multiples of $k$, where Lemma W.1 makes $G$ vanish identically, so $c_2 = 0$ at
  every point — a degenerate choice of my own, not a property of the problem. Second
  pass, at generic $\ell$: $c_2 \in [0.30, 0.48]$ at $7$ of the $9$ geometric points
  and exactly $0$ at the $2$ where $\ell \equiv 0 \pmod k$, so the interval clause
  fails at those two; and the clause "$c_2$ varies by less than 20 % in $\ell$"
  **fails outright** — $c_2$ runs $0.069 \to 0.240$ at $k = 211$, a factor $3.5$,
  because $c_2$ depends on $\ell \bmod k$ (Lemma W).
- **P2 fails at the flat end.** $\ell^1/\ell^2 \in [0.53, 1.80]\ln k$ at $10$ of the
  $12$ generic points, but $2.17$–$2.71\,\ln k$ at $\ell = 2k+1$, where Lemma W.2
  gives the exact value $\sqrt{\varphi(k)}$. Registered band $[0.40, 1.60]\ln k$.
- **P3 holds exactly**: Parseval relative error $\le 1.6\cdot10^{-16}$ at every point.
- **P4 holds at all three scales**: $0.450$, $0.452$, $0.452$ against the registered
  $[0.4, 1.6]$ — the clause the verdict rests on.
- **P5 (the verdict, registered before the check) stands**, with one amendment
  against itself: I registered that exponent pairs "attach but are worth only a
  logarithm". The check shows the honest figure is a *constant factor* $1.42$, and
  separately that Section 4.4's stated reason for dismissing exponent pairs is wrong
  (§3). Both corrections run against my own registered wording.

## 8. Owed

- The per-$k$ square-root behaviour $|\Xi_k| \approx c_2k$ is measured (section 4.2,
  median $0.84$–$1.02$), not proved; §4's budget is therefore an accounting of what a
  *proof* of the $j$-side would buy, which is a constant.
- $c_2 = 0.332$ is an average over nine $(k,\ell)$ points at three scales, not a
  derived constant; its $\ell \bmod k$ dependence (Lemma W) means the true per-block
  constant is an average over the distribution of $\ell \bmod k$ across passages,
  which I did not compute.
- The claim that Abel summation against $G_1$ costs a factor $k$ unless split into
  $\ell \bmod k$ humps is an estimate, not a written-out bound.
