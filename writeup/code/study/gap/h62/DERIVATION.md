# gapH62: the mixed cells of the cluster large sieve for the hyperbola; the Bombieri–Iwaniec dictionary (loops 522–527, fork)

Object (h57 convention): hull of $\{(a, \lfloor Y/a\rfloor + 1): a \in (Y^{0.41}, \sqrt Y]\}$; directions $v = (q, p')$ primitive with slope $p'/q \in [1, Y^{0.18})$, $n = qp'$, $r = \sqrt Y$, $h_v = 2\sqrt n$, $G_v = rh_v$, $\lambda_v = 2n^{3/2}/r$, $s_v = \bar p'/q$ ($\bar p' = p'^{-1} \bmod q$), $T = Y^{1/6}$, $D \asymp T^2\ln Y$ directions with $\lambda \asymp 1$.

## 1. Structure of the mixed sum (derived)

The edge indicator is $E_v(r) = F_v(\{G_v\}, \{\lfloor G_v\rfloor s_v\})$ (h36 (b), h49 Lemma 1; the drift $\tau_v$ is frozen over the window). Expanding $F_v$ on $\mathbb T^2$:
$$E_v(r) = \sum_k \hat c_v(k)\, e\bigl(k_1 G_v + k_2\lfloor G_v\rfloor\,\bar p'/q\bigr) \qquad\text{(floor form)},$$
and, writing $\lfloor G\rfloor = G - \{G\}$ and absorbing $e(-k_2\{G\}s_v)$ into the $\varphi$-dependence, the smooth form of h49/h53: $e(r\,\xi_{v,k})$ with $\xi_{v,k} = h_v(k_1 + k_2\bar p'/q) = 2\sqrt n\,(k_1q + k_2\bar p')/q$.

Three facts about the mixed frequencies ($k_2 \ne 0$):
1. They spread over a range $\asymp T$ (as the pure ones) with a **non-uniform** density: $\xi = 2\sqrt n\cdot s$, $s \in (0, 1)$ "random", so the density of $\xi$ is the product density of $2\sqrt n$ and $s$. A cell of length $1/H$ holds $\asymp D/(TH) = T/H$ members on average (same count as the pure cells), but the near-resonant pair count is $\int\rho^2/(\int\rho)^2$ times the uniform-Poisson value (measured $2.0$–$2.2$, `density_check.py`: $5537$ pairs against $4961$ from the empirical density and $2472$ from the uniform density; no exact coincidences among $2050$ frequencies).
2. The multiplier of $\bar p'/q$ is $k_2\lfloor G_v\rfloor$: an **integer** in the floor form, but one that depends on $v$ through $\lfloor 2r\sqrt{qp'}\rfloor \bmod q$, a pseudo-random residue; in the smooth form it is the real number $k_2 G_v$. Section 86's "no reciprocity because the multiplier is not an integer" is the smooth-form statement; the floor form shows the true obstruction: the multiplier is an integer that is **coupled to the direction by a floor**.
3. Over an $r$-window of length $H$, $\lfloor G_v\rfloor$ runs through $Hh_v \asymp HT$ consecutive integers, so $\lfloor G_v\rfloor \bmod q$ is uniform per direction (h41 Lemma 3): this is why the mean theorem holds. The second moment needs the **pair** $(\lfloor G_v\rfloor \bmod q_v, \lfloor G_w\rfloor \bmod q_w)$ to be jointly uniform along the window for near-resonant pairs.

## 2. The Bombieri–Iwaniec / Huxley dictionary (derived; the recalled parts marked)

Bombieri–Iwaniec bound $S = \sum_{m \sim M}e(TF(m/M))$ by: short intervals of length $N$ on which $TF$ is a cubic polynomial up to $o(1)$; the first-derivative value $TF'(x_0)/M$ approximated by a Farey fraction $a/q$ (Dirichlet, $q \le Q$); Poisson on each short interval, which after the complete cubic sum mod $q$ produces terms $e(\text{Legendre value} + h\bar a/q + \text{quadratic in } (\eta - h/q))$ with the dual integer $h$ and the modular inverse $\bar a$; Cauchy–Schwarz and a large sieve over the short intervals, whose quality is governed by the number of **coincidences** of the resonance vectors (the first spacing problem: pairs of arcs whose vectors $(a/q, \text{Legendre value}, \text{quadratic coefficient}, \ldots)$ agree within tolerances) and of their duals (the second spacing problem). [recalled: Bombieri–Iwaniec 1986, Huxley *Area, Lattice Points and Exponential Sums* 1996 chapters 7–8 and 14–17; high confidence on the structure, medium on chapter numbers.]

For the divisor problem $F(m) = Y/m$ the first derivative is $-Y/m^2 = -(\text{slope of } xy = Y \text{ at } x = m)$. Hence:

| hyperbola hull (ours) | Bombieri–Iwaniec |
|---|---|
| edge direction $(q, p')$, slope $p'/q \approx Y/a^2$ | Farey fraction $a/q$ approximating $F'$ at the arc centre |
| edge $x$-extent $\asymp q\cdot W \asymp q$ | short interval length $N$ |
| $\lambda \asymp 1$ ($n = qp' \asymp Y^{1/3}$) | the self-consistent scale $F''N^2 \asymp 1$, i.e. $Q$ such that one Farey spacing $1/q^2$ equals the slope change over one arc ($2Yq/a^3$): $Q \asymp a\,Y^{-1/3}$, so $q \asymp aY^{-1/3}$ and $qp' \asymp Y^{1/3}$ |
| tangent value $G_v = 2\sqrt{qp'Y}$ = Legendre transform of $xy = Y$ at slope $p'/q$ | Legendre value of the arc (the phase at the stationary point) |
| $\bar p'/q$ | $\bar a/q$ from the complete sum mod $q$ |
| $(G_v, \lambda_v, \bar p'/q)$ | resonance vector |
| near-resonant pairs $\lvert\xi_v - \xi_w\rvert < 1/H$ | coincidences (first spacing problem) |

So the integer hull of the hyperbola **is** the Bombieri–Iwaniec Farey dissection at the self-consistent $Q$ (the scale at which Huxley's method is critical). The dictionary of objects holds. The dictionary of **mechanisms** does not, for three reasons:

(a) **No inner sum.** In BI each arc carries a sum of $N$ terms, Poisson shortens it to $\asymp F''N^2 \cdot (\ldots)$ dual terms, and the saving comes from this shortening plus the large sieve. In our $W(r) = \sum_v \hat c_v(k)e(\ldots)$ each direction contributes **one** bounded term (the edge indicator's Fourier coefficient); there is nothing to shorten. $W(r)$ is already the "dual side" of BI with $D$ terms, and the needed statement is $W(r) = o(D)$.

(b) **The arithmetic multiplier.** BI's $e(h\bar a/q)$ has the dual integer $h$ independent of the arc, so for fixed $h$ the arithmetic part is a Kloosterman fraction and Kuznetsov/Weil apply (this is the second spacing problem's input). Ours is $e(k_2\lfloor G_v\rfloor\bar p'/q)$ with $\lfloor G_v\rfloor \bmod q$ a floor-coupled pseudo-random residue: for fixed $q$ and $r$, the sum over $p'$ is $\sum_{p'}e(k_1\cdot 2r\sqrt{qp'} + k_2\lfloor 2r\sqrt{qp'}\rfloor\,\bar p'/q)$, a Kloosterman fraction whose numerator is a different residue for each $p'$. Expanding the floor ($e(k_2\lfloor G\rfloor\bar p'/q) = e(k_2G\bar p'/q)\,e(-k_2\{G\}\bar p'/q)$ and Fourier in $\{G\}$) brings back the smooth form with real multipliers; expanding instead $x \mapsto e(k_2 G x)$ on $x = \bar p'/q \in [0, 1)$ in a Fourier series gives $\sum_m c_m(k_2G_v)\,e(m\bar p'/q)$, genuine Kloosterman fractions but with weights $c_m(k_2 G_v)e(k_1G_v)$ that oscillate in $p'$ with second derivative $\asymp r\sqrt q\,p'^{-3/2} \asymp T^2 \gg 1$: faster than any period of the Kloosterman phase. Weil needs slowly varying weights; van der Corput is trivial for $F'' \gg 1$; Poisson lengthens the sum ($F' \asymp T^3$ stationary points against $\asymp T$ terms). Even the **marginal** statement, equidistribution of $\lfloor 2r\sqrt{qp'}\rfloor \bmod q$ over $p'$ at a single $r$, is a "$\sqrt{\cdot} \bmod q$" problem at a supercritical scale with no known method.

(c) **What the spacing problems bound.** They bound the **number** of coincidences, and the large sieve then uses absolute values. For us the number of near-resonant pairs is $\asymp D\cdot T/H$ by equidistribution (Poisson with the empirical density, measured), and that number is exactly the (V) threshold: a bound on the count can never give a power saving. The saving must come from the phase $e(R(\xi_v - \xi_w))$ summed over the pairs, which BI never exploits. (section 86's observation for the disc, confirmed here for the hyperbola.)

**Conclusion.** The Huxley spacing lemmas give the threshold, not a saving: $\delta = 0$ from the dictionary. The pointwise hull law and Huxley's lattice-point bounds live on the same Farey dissection but ask different questions: Huxley bounds $\sum_a\psi(Y/a)$ (a sum over the arcs of their inner sums, where the hull's edge structure is only a bookkeeping device), we need the count of arcs with a given local property at a single $Y$.

## 3. The exact obstruction (derived)

Window second moment of the mixed part $=\sum_{(v, w)}\hat c_v\overline{\hat c_w}\cdot\frac1H\int_R^{R+H}e\bigl(k_1(G_v - G_w) + k_2(\lfloor G_v\rfloor\bar p'_v/q_v - \lfloor G_w\rfloor\bar p'_w/q_w)\bigr)dr$. For a pair, the integrand is a function on the torus $(G_v \bmod q_v, G_w \bmod q_w)$ sampled along the line of direction $(h_v, h_w)$ over a length $H$. It equidistributes (and the pair contributes $o(1)$) unless the frequency vector $(h_v/q_v, h_w/q_w) = (2\sqrt{\sigma_v}, 2\sqrt{\sigma_w})$, $\sigma = p'/q$ the slope, is nearly rationally dependent at the window's resolution:
$$\bigl\|\,2a\sqrt{\sigma_v} - 2b\sqrt{\sigma_w}\,\bigr\| < \frac{C}{H}\quad\text{for some } 1 \le a \le q_v,\ 1 \le b \le q_w \quad (\ast)$$
(Erdős–Turán–Koksma in two dimensions). So

**Statement M$^{\rm hyp}_R$ (what (V$'_{\rm hyp}$, mixed) needs).** $\sum$ over near-resonant pairs $(v, w)$ satisfying $(\ast)$ of $|\hat c_v\hat c_w|$ is $\ll (T/H)^{1 - \delta}D$. The pairs with $(\ast)$ are a Diophantine coincidence problem for **square roots of rationals** with denominators $\le T$: the set $\{2a\sqrt{\sigma_v}: v, a \le q_v\}$ has $\sum_v q_v \asymp DT$ elements in a range $\asymp T\sqrt{\sigma_{\max}}$, so the uniform-Poisson count of pairs within $1/H$ is $\asymp D^2T/(H\sqrt{\sigma_{\max}})$, far above $D T/H$: the trivial count does not even recover the threshold, and the statement needs the **joint** structure (a pair is both near-resonant in $\xi$ and nearly dependent in $(\ast)$) or cancellation among the non-equidistributed pairs. It is a two-dimensional Diophantine pair problem, not a Kloosterman sum: Weil, Kuznetsov and the spacing lemmas do not apply as they stand. **Open**, with this exact formulation.

Remark: for the disc (section 86) the same analysis holds with $\sigma_v \to |v|^2/\ldots$; the integer-radius Hypothesis M of section 79 is the analogous statement at integer $r$ with fixed multipliers; the three problems share the floor coupling.

## 4. Numerics (`mixed_cells.py`, `density_check.py`; computed)

$\hat c_v(k)$ by a $48\times48$ grid in $(\varphi, \theta)$ of the exact h42 indicator per direction ($\lambda \in [0.3, 6]$). $B$ = bilinear form over pairs with $|\xi_v - \xi_w| < 1/H$, Fejér kernel, phase $e(R(\xi_v - \xi_w))$; $B_{\rm abs}$ its trivial bound; $\sqrt{}$-scale $= \sqrt{\#\text{pairs}}\cdot\overline{|\hat c|}^2$; $W(r)$ the single-$r$ sum for 50 random $r$ in the window, smooth and floor forms, against $\sqrt{\sum|\hat c|^2}$.

| $Y_0$ | $H$ | $k$ | $D$ | pairs (uniform Poisson) | $\sum\lvert\hat c\rvert^2$ | $B$ | $B_{\rm abs}$ | $\sqrt{}$-scale | $\lvert W\rvert_{\rm rms}$ smooth / floor | $\sqrt{\sum\lvert\hat c\rvert^2}$ |
|---|---|---|---|---|---|---|---|---|---|---|
| $10^9$ | 20 | (0,1) | 2050 | 5537 (2472) | 47.1 | $-0.48$ | 163 | 1.4 | 6.61 / 7.77 | 6.87 |
| $10^9$ | 20 | (1,1) | 2050 | 1723 (1503) | 6.55 | $-0.02$ | 5.8 | 0.12 | 2.52 / 2.58 | 2.56 |
| $10^9$ | 20 | (1,0) pure | 2050 | 3703 (3652) | 41.0 | $+57.0$ | 79 | 1.0 | 11.87 | 6.40 |
| $10^9$ | 60 | (0,1) | 2050 | 3603 (824) | 47.1 | $-0.45$ | 102 | 1.1 | 6.29 / 7.82 | 6.87 |
| $10^9$ | 60 | (1,1) | 2050 | 653 (501) | 6.55 | $-0.05$ | 2.3 | 0.07 | 2.06 / 2.44 | 2.56 |
| $10^9$ | 60 | (1,0) pure | 2050 | 1475 (1217) | 41.0 | $+56.3$ | 58 | 0.6 | 10.12 | 6.40 |
| $4\cdot10^9$ | 20 | (0,1) | 3450 | 10905 (5495) | 79.8 | $-2.86$ | 331 | 2.0 | 8.98 / 9.28 | 8.93 |
| $4\cdot10^9$ | 20 | (1,1) | 3450 | 3901 (3314) | 11.2 | $+0.05$ | 13.4 | 0.18 | 3.27 / 2.98 | 3.35 |
| $4\cdot10^9$ | 20 | (1,0) pure | 3450 | 8301 (8210) | 69.3 | $+104.7$ | 172 | 1.5 | 13.01 | 8.33 |

Readings. (i) **Mixed cells cancel completely**: $|B|$ is at the square-root scale ($0.5, 0.02, 2.9$ against $1.4, 0.12, 2.0$) while the trivial bound is $100$–$300$: the near-resonant mixed pairs behave as independent random phases. (ii) **The single-$r$ mixed Weyl sums are exactly at square-root size** for every sampled $r$: rms $6.61$ against $\sqrt{47.1} = 6.87$, $2.52$ against $2.56$, $8.98$ against $8.93$; the floor form is $10$–$15$ % larger with a heavier tail (max $20$ against $14$). (iii) **The pure-norm cells do not cancel at this size**: $B = +57, +105$ against $B_{\rm abs} = 79, 172$, and $|W_{\rm pure}|_{\rm rms}$ is $1.6$–$1.9$ times $\sqrt{\sum|\hat c|^2}$: the pure part carries the positive same-$n$ and adjacent-$n$ correlations (several factorisations $qp' = n$ share the frequency $2k_1\sqrt n$ exactly; adjacent $n$ have phases $e(R\Delta\xi) \approx e(1/\lambda)$ that vary slowly), the finite-size face of section 75's structure. So at $Y \sim 10^9$–$4\cdot10^9$ ($T = 32$–$40$) the mixed part is, numerically, the **easy** part and the pure part the hard one, the reverse of the proof situation (sections 86, 89): the pure part has a route (twisted shifted divisor convolution, gapH61) and the mixed part has none.

## Status

| item | label |
|---|---|
| floor form of the mixed phases; multiplier is an integer coupled by a floor | derived |
| hull = Bombieri–Iwaniec dissection at the self-consistent $Q$; object dictionary | derived (BI/Huxley structure recalled, high) |
| mechanism dictionary fails: no inner sum, floor-coupled multiplier, spacing lemmas bound counts only | derived |
| $\delta$ from Huxley's spacing problems | none ($\delta = 0$): they give the threshold |
| exact obstruction: joint equidistribution of the residue pair along the window; condition $(\ast)$ on $\sqrt{\sigma_v}, \sqrt{\sigma_w}$ | derived; Statement M$^{\rm hyp}_R$ open |
| mixed near-resonant bilinear form at $\sqrt{}$-scale; single-$r$ mixed sums at $\sqrt{}$-size | computed ($Y \le 4\cdot10^9$) |
| pure-norm pairs positively correlated at this size | computed |
