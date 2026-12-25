# gapH89: the vertex law of the disc at integer radii, as a theorem with an explicit correction (loops 641-645)

Sources: VERTEX_THEOREMS_25DEC.md (real-radius theorem, per-direction model), GAP_25DEC.md sections 79 and 93, h46 and h52 (frozen directions, exact orbit model). Scripts here are copies of h52's `deficit_model.py`, `hull_measure.py`, `hull_dirs.py`; fresh runs at R = 100000, H = 600.

## 1. The Kronecker point is two-dimensional, not a circle of length n

Per direction $v = (p', -q)$, $t = |v|$, $n = t^2$, $N \equiv q\,p'^{-1} \pmod n$, $s = N/n$. At radius $r$ the model (exact for the disc, h41 Lemmas 1-3) reads the edge indicator off
$$\varphi_r = \{rt\}, \qquad \theta_r = \{\lfloor rt\rfloor N/n\} = \{rts - \varphi_r s\},$$
so $(\varphi_r, \theta_r)$ is a skew image of the point $r\,(t, ts) = r\,(\sqrt n, N/\sqrt n) \bmod 1$ on the **two-torus**. The brief's picture "one real parameter $r\sqrt n \bmod n$ on a circle of length $n$" is wrong: $\theta$ needs $r\sqrt n \cdot N/n \bmod 1$, which is $r\sqrt n \bmod n$ only when $N \equiv 1$. The integer-$r$ orbit is a Kronecker flow with frequency vector $(\sqrt n, N/\sqrt n)$; it equidistributes on $\mathbb T^2$ as $H \to \infty$ iff no integer relation
$$k_1\sqrt n + k_2 N/\sqrt n = (k_1 n + k_2 N)/\sqrt n =: A/\sqrt n \in \mathbb Z$$
holds, i.e. iff $A^2/n$ is never a perfect square. With the skew ($\theta$ involves $\lfloor rt\rfloor$, not $rt$) the exact frozen condition is h52's: $(A^2 + k_2^2)/n = j^2$ for some $(k_1, k_2)$, $k_2 \ge 1$: a lattice vector of integer length $j$ at height $k_2$ in the lattice $L_v$ (Pythagorean directions, $t \in \mathbb Z$, are the degenerate case). Then for **every** integer $r$
$$k_1\varphi_r + k_2(\theta_r + s\varphi_r) + c(r) \equiv 0 \pmod 1, \qquad c(r) = \operatorname{sign}(A)\,r\,(j - \sqrt{j^2 - k_2^2/n}),$$
(h52, residual $< 5\cdot10^{-9}$ on 11080 resonances). The offset $c(r)$ moves by $O(1)$ only after $r$ changes by $\asymp 2jn/k_2^2 \asymp n^{3/2} \asymp R$: frozen directions stay frozen for every $H \ll R$, however large relative to $R^{1/3}$. **The brief's conclusion "all relevant directions equidistribute for $H \ge r^{1/3}$" is false** for this reason; the brief's clause (iii) is refuted below.

Non-frozen directions: Weyl equidistribution on $\mathbb T^2$ needs $\|k\cdot(\sqrt n, N/\sqrt n)\| \gg 1/H$ for the low modes; the mean over directions of these Weyl sums is h46's Hypothesis M (pure-$a$ terms proved by van der Corput, mixed terms open). The exact model confirms the class is unbiased (section 3, clause A).

## 2. Statement

**Theorem I (integer radii; derived + registered; conditional on Hypothesis M for the non-frozen class).** For integer $r \in [R, R + H)$, $H \to \infty$, $H = o(R)$,
$$\frac1H\sum_r r^{-2/3}f_0(D_r) = \frac{4I}{\pi} + \Delta(R, H) + o(1), \qquad \Delta(R, H) = R^{-2/3}\Bigl[\,4 + \sum_{v\ \rm frozen}\bigl(\bar E_v^{\rm orbit}(R, H) - \bar E_v^{\rm unif}\bigr)\Bigr],$$
where $\bar E_v^{\rm orbit}$ is the average of the exact edge indicator along the frozen orbit (the relation above with $\varphi_r = \{rt\}$ and the branch of $\theta$ uniform for $k_2 \ge 2$), $\bar E_v^{\rm unif}$ its $(\varphi, \theta)$-uniform average, and the $+4$ accounts for the four axis edges lost and eight near-axis edges gained at integer radii. The correction $\Delta(R, H)$ is negative, of size $0.014$-$0.034$ for $R \in [5\cdot10^3, 1.6\cdot10^5]$ and $H \in [600, 6000]$, depends on both $R$ and $H$ (the frozen fraction grows with $R$ at fixed $H$, section 93), and has no closed form; it tends to $0$ only for $H \gg R$ (unfreezing) or in the $N$-parametrisation $x^2 + y^2 \le N$ (section 70's lemma, proved: the real-radius theorem).

Labels: the frozen-orbit relation is proved (exact algebra); $\Delta$ is derived (one modelling assumption: uniform branch for $k_2 \ge 2$) and computed; the non-frozen class's unbiasedness is computed (exact model) and conditional on Hypothesis M as a theorem; the identity "hull = model" is exact for the disc.

## 3. Fresh registered test (PREDICTION.txt, sha `bd7c977e…`, 18:25:37 UTC; hull run after)

Exact model first (`deficit_model.py exact 100000 600`, 44 s, 67736 directions, 38260 resonant, 224 Pythagorean): $\Delta_{\rm model} = -0.020027$ (Pythagorean $+0.00654$, resonant $-0.02478$, generic $+0.00006$); derived orbit form $\Delta_{\rm line} = -0.018835$. Then exact hulls (`hull_measure.py int 100000 600 1`, 123 s): integer radii $3.43546 \pm 0.00190$, random real radii $3.45205 \pm 0.00189$ (against $4I/\pi = 3.45369$), $\Delta_{\rm hull} = -0.01659 \pm 0.00268$.

| clause | prediction | result | verdict |
|---|---|---|---|
| A: generic class unbiased, $< 0.002$ | yes | $0.00006$ | pass |
| B: $\Delta_{\rm hull}$ within 2 se of $-0.020027$ | | $1.3$ se | pass |
| C: $\Delta_{\rm hull} + 2\,{\rm se} < -0.005$ (deficit does not vanish at $H = 600 \gg 3R^{1/3} = 139$) | refuted vanishing | $-0.0112$ | pass |
| D (recalled, h52): three earlier settings within 2 se | | $0.5, 1.9, 1.7$ se | 3/3 |

**3 of 3 fresh clauses.** The brief's hypothesis that the deficit vanishes for $H \ge 3R^{1/3}$ is refuted at $4.3$ se.

## 4. What this settles and what stays open

- Settled: the integer-radius law is the per-direction model evaluated on the two-torus Kronecker orbit; frozen directions (a lattice vector of integer length within the first lines; fraction $(\log T)^2/T$) carry the whole deficit; non-frozen directions are unbiased (exact model, $6\cdot10^{-5}$); the hull agrees at a fourth $(R, H)$ setting.
- Open: Hypothesis M (mixed Weyl sums over directions) for an unconditional theorem; the branch assumption for $k_2 \ge 2$ (the derived orbit form is $6$ % smaller in size than the exact model here, $-0.0188$ against $-0.0200$, the same unresolved gap as h52's $7$-$10$ %); a closed form for $\Delta$ does not exist (it depends on the resonance census of the window).

Files: `DERIVATION.md`, `PREDICTION.txt`, `REGISTERED.sha256`, `deficit_model.py`, `hull_measure.py`, `hull_dirs.py` (copies of h52), `deficit_model_100000_600_exact.json`, `model_100000_600.log`, `hull_100000_600.log`, `hull_int_vs_rnd_100000_600.json` if written by the script.


## Referee corrections (h95, 18:45 UTC)

1. The axis term is -4 R^(-2/3) (the four t = 1 edges absent at integer r), not +4; near-axis edges are already in the direction set. Delta = -4 R^(-2/3) + sum over Pythagorean and frozen directions of (E_orbit - E_unif).
2. Delta_model = -0.020027 carries a sampling sd of about 0.0016 from its 600 random reference radii (seeds: -0.0200, -0.0185, -0.0168); clause B combined se 0.0031; clause A value is noise at this level.
3. The frozen census is 56 % of directions at |k| <= 16; the deficit sits in modes |k| <= 4 and the split is stable in the cutoff. The sentence "frozen fraction (log T)^2/T" is wrong.
4. The Corollary of h92 needs a mode-cutoff lemma: directions frozen first at |k| > K differ from uniform by O(1/|k|) (proved); their count bound is heuristic (remainder labelled computed).
