# SYNC: sections 184–195 of GAP_25DEC.md into the three synthesis notes (fork h161, loops 1017–1020)

Drop-in replacements. Each OLD text is quoted verbatim and occurs exactly once in its file (checked by count). Apply in order within a file; the texts do not overlap. All new text in GitHub LaTeX, no Unicode math, emphasis never touching `$`.

Item 6 (stale labels): no `pending`, `running` or `unrefereed` label referring to h139, h144, h145, h154 or h158 exists in the three notes (grep). Nothing to do. (The 26 Dec forks are cited only through the GAP sections; the manuscript THEOREM_K_26DEC.md was already updated by the main session at 03:36, 03:51 and 04:03.)

Counts: WINDOW_PARITY 5 replacements, LOCATOR 8, PLAN 3; total 16.

---

## A. WINDOW_PARITY_25DEC.md (part 13)

### A1. Open item 6 (Rung E), line 229

OLD:
```
the lower bound $E \ge Y^{1/3}/9$ in the piecewise-linear model is for the full count [138, 142, 143], the window shell is polylog there [141]: the exit is a uniformity question (locating band divisors of $h$ consecutive integers), with no lower-bound technique in integer models with floor.
```
NEW:
```
the lower bound $E \ge Y^{1/3}/9$ in the piecewise-linear model is for the full count [138, 142, 143], now extended to pieces on congruence classes of index up to $Y^{1/4}/4$ with a constant linear in the index, $E \ge Y^{1/3}/(5.7q + 7)$ at every $Y$ (Theorem Q via Lemma Q on sums of periodic functions [194, refereed 195]); the window shell is polylog there [141]: the exit is a uniformity question (locating band divisors of $h$ consecutive integers), with no lower-bound technique in uniform integer models with floor, and the analytic route (Li 2026, $N^{9/28}$ randomised) factors the integers within $H = N^{9/28}$ of the point where the count is read, which under the rule are candidates whichever side the transition lies [184].
```

### A2. New paragraph after "Added since 46", line 237 (append)

OLD:
```
increments of $V$ a signed divisor sum [164]; Theorem H bounds the smooth depth channel by $Y^{\theta + \varepsilon}$ at every $Y$ [159, 162, 168].
```
NEW:
```
increments of $V$ a signed divisor sum [164]; Theorem H bounds the smooth depth channel by $Y^{\theta + \varepsilon}$ at every $Y$ [159, 162, 168].

**Added since 47, the night of 26 Dec** [179–195]: the variance law derived as a class-coherent divisor sum over squarefree $s$, $\mathrm{Var}_WR = \sum_s\mathbb E_\theta[(\sum_mS_{sm^2}(\{m\theta\}))^2]$, within $2$ % of the five-seed mean, refereed with two constants corrected (mean band-divisor count $(6/\pi^2)\ell$, $dn = \frac23 2^{-2/3}T^2\lambda^{-1/3}d\lambda$) [179, 186]; the residual $Q = V - \mu - R$ is incoherent, a sum of $\asymp T^2\ell$ bounded, conditionally mean-zero, nearly uncorrelated functions of $Y \bmod x^2$ with $\mathrm{Var}\,Q = 0.0255\,T^2\ell$ (one log, constant to $1$ %), so its every-$Y$ law is a large-deviation bound, not a Voronoi sum [185, 192]; $R(Y) = \sum_na_ne(2\sqrt{n(Y + 1)})$ with $a_{sj^2} = \sum_{m \mid j}\hat c_{sm^2}(j/m)$, the shape of the truncated Voronoi series of $\Delta(Y)$; its trivial bound is $0.75\,\mu$, so the every-$Y$ constant needs any power saving, and its extremes are Gaussian at three scales (registered) [188]; Theorem R$^{\prime}$: the directions with $q \le Y^{1/9 - \varepsilon}$ are $o(\mu)$ at every $Y$ by type I, while the square directions $Y^{1/9} < q, p^{\prime} < Y^{2/9}$ (share $0.17\,\mu$, tending to a constant) defeat type I, Cauchy–Schwarz and the B-process, so every $Y$ gives the bounded-ratio law $V = \mu(1 + O(0.2)) + Q + o(\mu)$ [193]; the constant $c^{\prime}$ has three forms, $2^{4/3}I/\pi^2$, $\lim\gamma^{-1/3}\int_0^1\min_k(k^2\gamma + \|k\beta\|)\,d\beta$ and $\int F\,d\mu$ over the modular surface, equal by a theorem proved modulo the routine assembly of the vertex manuscript restricted to one arc and the recalled horocycle equidistribution [177, 182, 187, 189, 191]; Li's $9/28$ read against the rule: the smoothing identity pins the factored integers to the point where $D$ is read [184]; the lower bound extended to congruence pieces, Theorem Q with a linear constant [190, 194, 195].
```

### A3. "What 47 means", line 239, last two sentences

OLD:
```
whose edge step factors the candidates [142]. The last five points need either K$_8$ at the scale $T\ln(A/z)$ [176], now a bound on the shift-coupled residual $Q$ alone [175], or the phase form of $M_R^{\rm hyp}$ (every prime), or a way to locate the band divisors of $h$ consecutive integers below $Y^{1/3}$ without factoring, or a lower bound in an integer computation model with floor [141].
```
NEW:
```
whose edge step factors the candidates, on whichever side of the evaluation point the smoothing transition lies [142, 184]. The route to 48 (the exact constant at every $Y$ on the whole band) is now two bounds [185, 188, 193]: (i) a power saving in the coherent part $R$ over the square box $Y^{1/9} < q, p^{\prime} < Y^{2/9}$, equivalently in the $x$-sums above $X = Y^{0.46}$, which no known exponent pair reaches (van der Corput's pair gives $X < Y^{4/9}$, Huxley's and Bourgain's $X < Y^{0.46}$, the conjectural pair $(\varepsilon, 1/2 + \varepsilon)$ the whole band), and (ii) a large-deviation bound at order $2j$ for the incoherent residual $Q$ ($j = 3$ with logarithms, $j = 4$ with margin). So 48 unconditional is equivalent in strength to progress on the exponent pair conjecture for the top $8$ % of the band in log measure; 48 conditional on that conjecture is a statement we can write, without a point. Of 49, the encoding face (band divisors of $h$ consecutive integers below $Y^{1/3}$ without factoring) is excluded by the rule itself, and the lower-bound face is a theorem about uniform integer models with floor, beyond present technique [141, 194]; the piecewise-linear model with congruence pieces is now closed [194].
```

### A4. "The every-prime statement", line 218, end of paragraph

OLD:
```
and integer $Y$ for the hyperbola are covered [79, 90].
```
NEW:
```
and integer $Y$ for the hyperbola are covered [79, 90]. After the split $V - \mu = R + Q$ [175, 185] the requirement reads: $R$ is a short Voronoi sum with smooth bilinear weights (plus an arithmetic remainder of at most $0.045\,\mu$) and needs a power saving over the square box of directions [188, 193]; $Q$ is incoherent with $\mathrm{Var}\,Q = 0.0255\,T^2\ell$ and needs a moment bound of order six (logs) or eight (margin) [185]; a block of $Y$ shorter than $z^2$ is the single-$Y$ statement, since no residue $Y \bmod x^2$ wraps [192].
```

### A5. The constant, line 172

OLD:
```
**The constant** *(reduction proved; value computed)* [68].
```
NEW:
```
**The constant** *(reduction proved; value computed; equal to the elementary integral $\lim\gamma^{-1/3}\int_0^1\min_k(k^2\gamma + \|k\beta\|)\,d\beta$ and to the modular-surface mean $\int F\,d\mu$, proved modulo the routine assembly restricted to one arc and the recalled horocycle equidistribution [177, 189, 191])* [68].
```

---

## B. LOCATOR_THEOREMS_25DEC.md

### B1. Status row Theorem 3.1, line 155

OLD:
```
| Theorem 3.1, vertex law, $c' = 0.69253$ | proved modulo routine assembly [VT]; $I$ computed |
```
NEW:
```
| Theorem 3.1, vertex law, $c' = 0.69253$ | proved modulo routine assembly [VT]; $I$ computed; $c' = 2^{4/3}I/\pi^2 = \lim\gamma^{-1/3}\int_0^1\min_k(k^2\gamma + \|k\beta\|)\,d\beta = \int F\,d\mu$ (modular surface), the identities proved modulo the same assembly restricted to one arc and the recalled horocycle equidistribution ([h154](../gap/h154/PROOF.md), refereed [h156](../gap/h156/REPORT.md); sections 177, 182, 189, 191), five decimals numerically |
```

### B2. Status row (V'), line 166

OLD:
```
| open; data satisfy (V$'$) with $\delta \to 1$, Gaussian moments
```
NEW:
```
| open; after the split $V - \mu = R + Q$ (sections 175, 185) the every-$Y$ requirement is (i) a power saving for the coherent part $R$ over the square box $Y^{1/9} < q, p^{\prime} < Y^{2/9}$ (Theorem R$^{\prime}$ of section 193 settles $q \le Y^{1/9 - \varepsilon}$; equivalently the $x$-sums above $X = Y^{0.46}$, out of reach of every known exponent pair) and (ii) a large-deviation bound for the incoherent residual $Q$, $\mathrm{Var}\,Q = 0.0255\,T^2\ell$ (section 185); unconditionally $V = \mu(1 + O(0.2)) + Q + o(\mu)$ at every $Y$ modulo the response-law model (section 193); data satisfy (V$'$) with $\delta \to 1$, Gaussian moments
```

### B3. Status row Theorem K, line 168

OLD:
```
conjectural ceiling $X \le Y^{2/5}$; score point 47 (section 178) |
```
NEW:
```
conjectural ceiling $X \le Y^{2/5}$ on the discrepancy route; on the $\alpha$-line alone the exponent pair $(1/6, 2/3)$ allows $X < Y^{4/9}$ and Huxley's or Bourgain's pairs $X < Y^{0.46}$ (section 193); score point 47 (section 178) |
```

### B4. Status row Floor, line 169

OLD:
```
the window shell is polylog in that model (Theorem W, h108) |
```
NEW:
```
the window shell is polylog in that model (Theorem W, h108); congruence pieces of index $\le q$, mixed moduli: $E \ge Y^{1/3}/(5.7q + 7)$ at every $Y$ for $q < Y^{1/4}/4$ (Theorem Q via Lemma Q, [h158](../gap/h158/THEOREM.md), refereed [h160](../gap/h160/REPORT.md); sections 194, 195); analytic methods outside the model (Li 2026) factor the integers within $H$ of the evaluation point, candidates under the rule (section 184) |
```

### B5. Section 8 bullet, line 143 (two edits)

B5a. OLD:
```
Theorem L of [h110](../gap/h110/THEOREM.md), refereed [h114](../gap/h114/REPORT.md)). The hull is not the model's optimum
```
NEW:
```
Theorem L of [h110](../gap/h110/THEOREM.md), refereed [h114](../gap/h114/REPORT.md)); for pieces on cosets of arbitrary sublattices of index $\le q$ with mixed moduli the constant is linear, $E \ge \sum_xw(x)/(16\sqrt{W_q} + 2) \ge Y^{1/3}/(5.7q + 7)$ with $W_q = q(q + 1)/2 + 1$, for $Y > 1024W_q^2$ (Theorem Q of [h158](../gap/h158/THEOREM.md), refereed [h160](../gap/h160/REPORT.md), sections 194, 195; the tool is Lemma Q: a sum of periodic functions with distinct periods $d_j$ cannot be $1$ on $W$ consecutive integers and $0$ on the next $W$ once $W \ge 1 + \sum d_j$; $x$-congruences cost nothing). The hull is not the model's optimum
```

B5b. OLD:
```
a method outside the model whose edge step factors the candidates (section 142).
```
NEW:
```
a method outside the model whose edge step factors the candidates (section 142): the smoothed sum determines $D$ exactly only at the point where the weight starts to fall, so the factored integers lie within $H$ of the point where the count is read, and under the rule they are candidates whichever side the transition lies; the one exemption is the Baker–Harman–Pintz interval as a whole, which gives a count parity, not a location (section 184).
```

### B6. Paragraph "The single-$Y$ fluctuation", line 175, append items (vi)–(x)

OLD:
```
per-hit change in $\{-1, 0, 1, 2\}$ with mean $0$ ([h130](../gap/h130/NOTE.md)).
```
NEW:
```
per-hit change in $\{-1, 0, 1, 2\}$ with mean $0$ ([h130](../gap/h130/NOTE.md)). (vi) Variance law (sections 179, 186): all directions with the same product $n = qp^{\prime}$ share $\lambda$ and the depth phase, all $n$ in a squarefree class $n = sm^2$ are harmonics of one angle $\theta_s = 2\sqrt{s(Y + 1)}$, distinct classes decorrelate over a window, so $\mathrm{Var}_WR = \sum_s\mathbb E_\theta[(\sum_mS_{sm^2}(\{m\theta\}))^2]$, within $2$ % of the five-seed mean; the two logarithms are the direction count ($C_1 = (4/\pi^2)2^{-2/3}\int\lambda^{-1/3}\sigma^2\,d\lambda$, mean band-divisor count $(6/\pi^2)\ell$) and the same-$n$ coherence ([h144](../gap/h144/NOTE.md), refereed [h151](../gap/h151/REPORT.md)). (vii) $R(Y) = \sum_na_ne(2\sqrt{n(Y + 1)})$, $a_{sj^2} = \sum_{m \mid j}\hat c_{sm^2}(j/m)$: a short Voronoi sum of length $Y^{1/3}$ with trivial bound $0.75\,\mu$, so any power saving gives the constant; extremes Gaussian at $10^8$–$10^{10}$, registered ([h153](../gap/h153/PROOF.md), section 188). (viii) The residual $Q = V - \mu - R$ is incoherent: independent-sum share $0.85$, same-$n$ $0.09$, classes $0.04$; $\mathrm{Var}\,Q = 0.0255\,T^2\ell$, one logarithm, constant to $1$ %; kurtosis $3.0$–$3.5$ ([h150](../gap/h150/NOTE.md), section 185). (ix) One term per $x$ is a function of $Y \bmod x^2$; a block of $Y$ shorter than $z^2$ is the single-$Y$ statement; the $r^{\prime} = 0$ Fourier line is the band-divisor count of the $1.31Y^{1/3}$ integers above $Y$, carrying $7.6\,\mathrm{Var}\,V$ with correlation $-0.95$ to the rest; the exact resonances $(rt, st)$ are cancelled by the neighbour covariances (registered prediction refuted), which is the response law ([h152](../gap/h152/PROOF.md), section 192). (x) Theorem R$^{\prime}$: the part of $R$ from $q \le Y^{1/9 - \varepsilon}$ is $\ll Y^{1/3 - \delta}\ell$ at every $Y$ (type I with the pair $(1/6, 2/3)$); the square directions $Y^{1/9} < q, p^{\prime} < Y^{2/9}$, share $0.17\,\mu$, defeat type I, Cauchy–Schwarz and the B-process ([h157](../gap/h157/PROOF.md), section 193).
```

### B7. Paragraph "The pointwise constant at a single $Y$", line 177, append

OLD:
```
and the current frame is the edge identity and the response law of the paragraph above.
```
NEW:
```
and the current frame is the edge identity and the response law of the paragraph above. In that frame (section 193) the single-$Y$ obstruction is the square box of directions $Y^{1/9} < q, p^{\prime} < Y^{2/9}$, the dual of the $x$-sums above $X = Y^{0.46}$; what is proved at every $Y$ is the bounded-ratio law $V = \mu(1 + O(0.2)) + Q + o(\mu)$ modulo the response-law model, and the exact constant on the whole band is equivalent in strength to an exponent pair beyond Huxley's and Bourgain's for the top $8$ % of the band in log measure.
```

---

## C. PLAN_GAP_25DEC.md (line 3)

### C1. The every-prime constant sentence

OLD:
```
both sharply posed and open (sections 86, 94, 100, 137, 139);
```
NEW:
```
both sharply posed and open (sections 86, 94, 100, 137, 139); after the split $V - \mu = R + Q$ the every-$Y$ requirement is a power saving for the coherent part $R$ over the square box of directions $Y^{1/9} < q, p^{\prime} < Y^{2/9}$ (settled for $q \le Y^{1/9 - \varepsilon}$ by Theorem R$^{\prime}$, section 193; equivalently the $x$-sums above $Y^{0.46}$, out of reach of every known exponent pair) plus a large-deviation bound for the incoherent residual $Q$, $\mathrm{Var}\,Q = 0.0255\,T^2\ell$ (section 185), so 48 unconditional is equivalent in strength to progress on the exponent pair conjecture, and 48 conditional on it is writable without a point;
```

### C2. "What 47 means"

OLD:
```
proved optimal up to a logarithm within the piecewise-linear lattice-count model for the full count (sections 138, 142, 143) and polylog for the window shell in that model, so the window wall is a uniformity statement (section 141); within the plan's rule it is not beaten, while for the full count Li 2026 reaches $N^{9/28}$ outside the model by factoring the edge (section 142);
```
NEW:
```
proved optimal up to a logarithm within the piecewise-linear lattice-count model for the full count (sections 138, 142, 143), extended to pieces on congruence classes of index up to $Y^{1/4}/4$ with a linear constant (Theorem Q, sections 194, 195), and polylog for the window shell in that model, so the window wall is a uniformity statement (section 141); within the plan's rule it is not beaten, while for the full count Li 2026 reaches $N^{9/28}$ outside the model by factoring the integers within $N^{9/28}$ of the point where the count is read, which are candidates whichever side the transition lies (sections 142, 184); of the last three points, 49 by encoding is excluded by the rule itself and 49 by a lower bound needs a uniform integer model with floor, beyond present technique (sections 141, 194), and 50 is the parity of $\pi(Y)$ in polylog time, a recognised open problem (section 136);
```

### C3. The constant

OLD:
```
$c' = 0.69253$ (Theorem P, sections 90 and 92, refereed);
```
NEW:
```
$c' = 0.69253$ (Theorem P, sections 90 and 92, refereed; the constant in three forms, Balog–Deshouillers integral, elementary integral of the deciding offset, modular-surface mean, equal by a theorem of sections 189 and 191);
```

---

## D. Notes for the main session

- B3 presumes the Farey-route result (fork h159) is not yet in; if h159 extends the unconditional range, add it to the Theorem K row and to A3/C1 ("van der Corput's pair gives $X < Y^{4/9}$" is the $\alpha$-line bound, not yet a theorem for the full block law).
- Section 188's phrase "the weights are arithmetic" was corrected by 193 (smooth bilinear plus a remainder $\le 0.045\,\mu$); the replacements above use the corrected form.
- LOCATOR section 7 (Theorem E paragraph, lines 119–125) still describes K$_8$ as the sharp every-prime form; that is consistent with 176 and not superseded (K$_8$ is now the bound on $Q$ alone, section 185); no edit proposed there beyond B2.
