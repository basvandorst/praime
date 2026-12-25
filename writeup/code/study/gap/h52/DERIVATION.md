# gapH52: the integer-radius deficit of the disc's vertex mean, derived and tested (loops 473-477)

Question (section 79 / h46). At integer radii the mean of $r^{-2/3} f_0(r)$ for the disc sits below the real-radius value
$4I/\pi = 3.4537$: $-0.0234 \pm 0.0013$ at $R = 20000$ over 6000 radii. Derive the deficit from the lattice-line model
(exact for the disc), register it at other $R$, test with exact hulls.

## 1. Mechanism (derived)

Model (h41 Lemmas 1-3, exact for the disc: h46 `exact_check.py` 0 mismatches, here `check_exact.py` 6/6 radii, hull $f_0$ =
model sum to the last edge). Direction $v = (p', -q)$ primitive, $t = |v|$, $n = t^2$, $N = q\,p'^{-1} \bmod n$, $s = N/n$;
at radius $r$: $\varphi = \{rt\}$, $\theta = \{\lfloor rt\rfloor N/n\}$, $\lambda = t^3/r$; edge iff the first lattice line
(depth $j + \varphi$, half-width $\sqrt{2(j+\varphi)/\lambda}$) holding a point holds two or more.

**Frozen directions.** For integers $(k_1, k_2)$, $k_2 \ge 1$, put $A = k_1 n + k_2 N$. If $(A^2 + k_2^2)/n = j^2$ is a perfect
square (the lattice vector $k_2 e_v + k_1 w_v$ at height $k_2$ has integer length $j$), then $k\cdot\alpha_v = A/t =
\pm\sqrt{j^2 - k_2^2/n}$ and, since $rj \in \mathbb Z$, for **every** integer $r$
$$k_1\varphi + k_2(\theta + s\varphi) + c(r) \equiv 0 \pmod 1, \qquad c(r) = \operatorname{sign}(A)\, r\,\bigl(j - \sqrt{j^2 - k_2^2/n}\bigr)
= \operatorname{sign}(A)\,\frac{r\,k_2^2/n}{\,j + \sqrt{j^2 - k_2^2/n}\,}.$$
(The leading-order form $r k_2^2/(2jn)$ of h46 fails when $j$ is small and $k_2 > 1$, e.g. $n = 370$, $k_2 = 3$, $j = 1$:
residual $0.5$; the exact form has residual $< 5\cdot 10^{-9}$ on all 11080 resonances with $|k| \le 4$, `dbg.py`.)
With $\varphi_r = \{rt\}$ known, the relation determines $\theta_r$ exactly for $k_2 = 1$ and up to a $k_2$-fold branch for
$k_2 \ge 2$ (branch taken uniform: the one modelling assumption). The integer-radius edge probability of a frozen direction
is therefore the average of the exact indicator along this orbit, computable without the hull:
`P_line_orbit` in `deficit_model.py`. Pythagorean directions ($t \in \mathbb Z$): $\varphi = 0$, $\theta$ on the grid
$\frac1t\mathbb Z$ ($\theta = 0$: circle point, no edge). The four $t = 1$ axis edges exist at real radii and never at integer
radii ($-4$ edges); the near-axis large-$t$ edges (directions $(1, \pm m)$ up to $m \approx \sqrt{2r}$) are kept inside the
direction set for both kinds of radii.

**Non-frozen directions** are unbiased: with the census $|k| \le 16$ the "generic" class differs between integer and random
real radii by $-0.0002, -0.0008, -0.0004, -0.0008$ at $R = 5000, 10000, 20000, 40000$ (exact model, hull units; noise level
$\sim 0.001$). With $|k| \le 4$ the generic residual was $-0.012$ and with $|k| \le 8$ it was $-0.0046$ at $20000$: the
higher resonances carry real weight although each is small.

**Census.** Resonant directions among those with $\lambda \le 60$ (plus the near-axis ones): $8664/9616$ at $R = 5000$,
$18048/23720$ at $20000$, $47392/92536$ at $160000$ ($|k| \le 16$); of these $3516, 4392, 5180$ carry two independent
resonances (phase pair pinned to finitely many points; the orbit method covers them, as relation 1 alone is exact). The
dominant class is $k = (0, 1)$ and its mirror $(-1, 1)$ (lattice vector of integer length at height 1): $1208 + 1208$ directions
at $20000$, mean $j = 9.4$, carrying $-0.023$ of the $-0.027$ resonant deficit; $(-1, 2)$ carries $-0.0024$; all
$|k| \ge 5$ classes are below $10^{-4}$ each. 860 of the 1132 non-pinned $(0,1)$ directions at $20000$ are near-axis
($\min(|q|,|p'|) \le 3$, where $N \equiv -p' \bmod n$ for $q = 1$ gives $(N^2+1)/n = 1$: $j = 1$).

**Two things learned on the way.** (i) The uniform-$\varphi$ line average (the natural first guess) over-predicts the deficit by
$25\%$ at $20000$: for near-axis directions $\varphi = \{r(t - p')\}$ with $t - p' \approx 1/(2p')$ runs on a grid of
$2p'$ points, not uniformly; the exact orbit $\varphi_r = \{rt\}$ removes the error (`diag_line.py`: all non-near classes agree
to $10^{-4}$, the near-axis $(0,1)$ class carried the whole $-0.0054$ discrepancy). (ii) "Random real radii" $r = \sqrt S/4$ with
$S$ a random integer are **the same hulls** as $x^2 + y^2 \le N$ with $N = \lfloor S/16\rfloor$: the real-radius reference of
h46 and of this note *is* the $N$-average, so h46's statement that the $N$-parametrisation has no deficit is the same fact as the
real-radius theorem, and clause P5 below was ill-posed (see section 3).

## 2. Registered test (PREDICTION.txt, sha `542a89a0…`, 16:17:38 UTC, before the hull runs)

Prediction $\Delta_{\rm der}(R, H)$ = (orbit averages of the frozen classes $-$ the model's own random-real-radius averages of
the same directions) $- 4\,\overline{r^{-2/3}}$; measurement `hull_measure.py` (exact hulls, independent code: integer
radii $R..R+H-1$ against $H$ random $S$, seed 1).

| $R$ | $H$ | predicted $\Delta$ | band ($\pm 25\%$) | measured $\Delta \pm$ se | verdict | exact-model $\Delta$ |
|---|---|---|---|---|---|---|
| 5000 | 3000 | $-0.0321$ | $[-0.0401, -0.0241]$ | $-0.0306 \pm 0.0028$ | pass | $-0.0347$ |
| 10000 | 3000 | $-0.0175$ | $[-0.0219, -0.0131]$ | $-0.0219 \pm 0.0023$ | **fail by $2\cdot10^{-5}$** (1.9 se) | $-0.0202$ |
| 20000 | 6000 | $-0.0204$ | (calibration, h46) | $-0.0234 \pm 0.0013$ | 13 % low | $-0.0228$ |
| 40000 | 2000 | $-0.0186$ | $[-0.0233, -0.0139]$ | $-0.0154 \pm 0.0019$ | pass | $-0.0205$ |

P4 (class split, exact model at the measured radii): Pythagorean $+0.0108, +0.0118, +0.0086, +0.0057$; resonant
$-0.0336, -0.0233, -0.0260, -0.0220$; axis $-0.0116, -0.0079, -0.0050, -0.0034$; generic $|\cdot| \le 0.0008$: signs as
registered, resonant class the largest term at every $R$: **pass**. The derived resonant term is $7$-$10\%$ smaller in size than
the exact one at every $R$ ($-0.0312$ vs $-0.0336$, $-0.0214$ vs $-0.0233$, $-0.0242$ vs $-0.0260$, $-0.0209$ vs $-0.0220$):
the branch assumption for $k_2 \ge 2$ or the $|k| > 16$ remainder; not resolved.

P5 ($N$-average at $N_0 = 4\cdot10^8$, 1000 values): measured $3.5640 \pm 0.0018$ against the registered "within 2 se of
$3.4537$": **fails as registered, but the clause was wrong**: $N \in [4\cdot10^8, 4\cdot10^8 + 1000)$ is $r \in [20000,
20000.025]$, a single near-integer radius, not an average (at $N_0 = 10^8$ the same window gives $3.3993$, and the
$S$-offsets $16N, 16N+4, 16N+8$ give identical hulls, `ncheck.py`). The proper $N$-average over a window $\Delta r \gg 1$ is
the random-$S$ reference itself: $3.4532, 3.4523, 3.4538, 3.4522$ at the four $R$ against $4I/\pi = 3.4537$.

## 3. The law in $R$ (computed, irregular)

At fixed window $H = 2000$ (`deficit_model.py`, derived orbit averages, no hull):

| $R$ | 5000 | 10000 | 20000 | 40000 | 80000 | 160000 |
|---|---|---|---|---|---|---|
| $\Delta_{\rm der}$ | $-0.0339$ | $-0.0182$ | $-0.0235$ | $-0.0186$ | $-0.0197$ | $-0.0138$ |
| Pythagorean | $+0.0097$ | $+0.0116$ | $+0.0085$ | $+0.0057$ | $+0.0059$ | $+0.0063$ |
| resonant | $-0.0315$ | $-0.0217$ | $-0.0267$ | $-0.0209$ | $-0.0234$ | $-0.0188$ |
| axis $-4\overline{r^{-2/3}}$ | $-0.0122$ | $-0.0081$ | $-0.0053$ | $-0.0034$ | $-0.0021$ | $-0.0014$ |
| resonant directions | 8528 | 12428 | 17720 | 24868 | 34568 | 47392 |

There is no clean $-cR^{-1/3}(\log R)^a$: a power fit over the factor 32 in $R$ gives exponent $0.26$ for the total and
$0.15$ for the resonant class, with scatter of $\pm 30\%$ between neighbouring $R$ (the Pythagorean class, 136 directions at
$20000$, scatters by $20\%$ around its $R^{-1/3}$ law). The reason is structural: the deficit is a sum over the arithmetic
census of frozen directions (counts $\asymp T(\log T)^2$ with $T = R^{1/3}$, each weighted by an orbit average that depends on
$(j, k, s, \lambda)$), and at fixed $H$ the frozen fraction *grows* with $R$ (a resonance stays frozen while
$H \ll 2jn/k_2^2$, $n \asymp R^{2/3}$), which cancels most of the $R^{-1/3}$ dilution. The size stays $0.4$-$1\%$ of the
mean up to $R = 1.6\cdot10^5$. The deficit also depends on $H$ at fixed $R$: $-0.0204$ ($H = 6000$) against $-0.0235$
($H = 2000$) at $20000$.

## 4. Status

| item | status |
|---|---|
| frozen relation with the exact offset $c(r)$ | derived, residual $< 5\cdot10^{-9}$ on 11080 resonances |
| orbit average = integer-radius edge probability of a frozen direction | derived ($k_2 = 1$ exact; $k_2 \ge 2$ branch assumption) |
| non-frozen directions unbiased | computed ($\le 0.0008$ at four $R$, census $\lvert k\rvert \le 16$) |
| $\Delta(R, H)$ predictions | derived; registered 3 values: 2 pass, 1 at the band edge (1.9 se) |
| class split signs | registered, pass |
| $N$-average clause | registered, fails; clause ill-posed (single radius); corrected statement computed |
| law in $R$ | computed: irregular, exponent $0.15$-$0.26$ at fixed $H$, no closed form |

Files: `deficit_model.py` (census, orbit averages, exact-model class totals; `deficit_model_R_H[_exact].json`),
`hull_measure.py` (+ `hull_R_H.json`, `hull_N_*.json`, logs), `check_exact.py`, `diag_line.py` (+ json/log), `grid_test.py`,
`quick_pin.py`, `ncheck.py`, `dbg.py`, `PREDICTION.txt`, `REGISTERED.sha256`, `hull_dirs.py` (copy of h46).
