# h216: cancellation inside the near-rationality classes

Registered 21:58:51 UTC 26 Dec 2026 (`PREDICTION.txt`, `REGISTERED.sha256`), run 22:00–22:20 UTC.
Reference minimiser: `../h213/core.py` (= h210 `safe.py` criterion $k \le \sqrt{b/\gamma}$).
Protocol of section 256 throughout: random $Y$, no grid commensurate with the periods, every ratio
formed per $Y$ before averaging (so the $\mu \propto Y^{1/3}$ drift cancels), standard errors quoted.

## 1. Objects

Top-octave block $x \in (X, 2X]$, $X = \lfloor\sqrt Y/2\rfloor$; $\psi_x = \psi(\alpha_x - a_x)$;
narrow $= \{k_x > 0.44\gamma_x^{-1/6}\}$; passages $=$ maximal runs of consecutive narrow $x$ with
equal $(k, n, j)$; $B_\theta = \sum_{\text{passage}}\psi_x$; class
$j_{\min}(\theta) = \min(j \bmod k, -j \bmod k)$. Per $Y$ and class: $n_j$, $A_j = \sum|B|$,
$S_j = \sum B$ (**signed**), $Q_j = \sum B^2$.

The decisive statistic is
$$R_j = \frac{\mathrm{rms}_Y(S_j)}{\sqrt{\mathbb E_Y Q_j}},$$
which is **exactly $1$ under the random-sign null** ($\mathbb E[S^2] = \sum B^2$ when the signs are
independent of the magnitudes): $R_j < 1$ means cancellation beyond random signs, $R_j > 1$ coherence.

Scripts: `cls.py` (classes, 5 scales), `cls_wide.py` (sampling-width robustness), `freq.py`
(frequency spacing and passage-start regularity), `diffk.py` (h214's overlap test).

## 2. The decisive measurement (P1): inside a class the signs are random, to 5 %

`c1e6..c1e10.json`, $n_Y = 395, 299, 199, 150, 120$ random $Y$ per scale.

| $Y$ | $R_1$ | $R_2$ | $R_3$ | $R_{4\text{-}5}$ | $R_{6\text{-}9}$ | $R_{10+}$ |
|---|---|---|---|---|---|---|
| $10^6$ | $1.031 \pm 0.037$ | $0.981 \pm 0.031$ | $1.202 \pm 0.039$ | – | – | – |
| $10^7$ | $0.980 \pm 0.037$ | $1.011 \pm 0.036$ | $1.037 \pm 0.037$ | $0.959 \pm 0.038$ | – | – |
| $10^8$ | $0.866 \pm 0.047$ | $0.939 \pm 0.045$ | $0.994 \pm 0.044$ | $0.914 \pm 0.046$ | $0.896 \pm 0.043$ | – |
| $10^9$ | $1.000 \pm 0.055$ | $1.079 \pm 0.055$ | $1.148 \pm 0.068$ | $0.929 \pm 0.054$ | $0.969 \pm 0.048$ | $0.727 \pm 0.040$ |
| $10^{10}$ | $0.943 \pm 0.059$ | $1.019 \pm 0.061$ | $1.096 \pm 0.083$ | $1.058 \pm 0.068$ | $1.037 \pm 0.075$ | $0.777 \pm 0.044$ |

**P1 holds.** All but two entries lie in the registered $[0.75, 1.25]$; the exceptions are the
$j_{\min} \ge 10$ class at $10^9$ and $10^{10}$ ($0.727$, $0.777$), a class carrying $2.2$ % and
$11.2$ % of the mass. The depression at $10^8$ is a *sampling-width artefact*, not structure: with the
$Y$ window widened from $1$ % to $20$ % of $Y$ (`cls_wide.py`, `w1e8.json`, fresh seed) the same
classes give $R = 0.955, 1.009, 1.055, 1.014, 0.941$ and $R_{\rm global} = 0.971$ against $0.883$.
**On the robust sampling the null holds to 5 %.** Reported as a defect of my own first estimator, in
the spirit of section 256.

No class carries a systematic bias: $|\mathbb E_Y S_j| / \mathrm{SE}$ never exceeds $2.09$ over all
six class-by-scale tables (max $+2.07$ at $j_{\min} \in [6,9]$, $10^8$; $-2.09$ at $10^9$).

The naive exponent $-\ln(\mathrm{rms}\,S_j/A_j)/\ln n_j$ reads $0.417$–$0.501$ rather than $0.5$,
which is **not** a deviation: $\mathrm{rms}(S)/A = n^{-1/2}\cdot\mathrm{rms}(B)/\mathbb E|B|$ and the
second factor is the spread of $|B|$ within the class ($1.17$–$1.30$). $R_j$ is the clean statistic.

## 3. What that would buy (P2): a power beyond what 48 needs

| $Y$ | $\mu$ | $P$ | $\bar k$ | $\sum\|B\|/\mu$ | $T_{\rm cls}/\mu$ | $\mathrm{rms}\,C_{\rm nar}/\mu$ | $T_{\rm cls}/\sum\|B\|$ | $\sqrt{\bar k/2P}$ | $T_{\rm cls}/\mathrm{rms}\,C$ |
|---|---|---|---|---|---|---|---|---|---|
| $10^6$ | $47.6$ | $42.5$ | $4.96$ | $0.3517$ | $0.0830$ | $0.0755$ | $0.2351$ | $0.2415$ | $1.099$ |
| $10^7$ | $103.6$ | $100.0$ | $7.08$ | $0.4193$ | $0.0792$ | $0.0587$ | $0.1893$ | $0.1882$ | $1.349$ |
| $10^8$ | $223.5$ | $223.5$ | $10.11$ | $0.4888 \pm 0.0020$ | $0.0639 \pm 0.0018$ | $0.0427$ | $0.1307$ | $0.1504$ | $1.496$ |
| $10^9$ | $481.4$ | $483.3$ | $14.76$ | $0.5516$ | $0.0620$ | $0.0407$ | $0.1119$ | $0.1236$ | $1.523$ |
| $10^{10}$ | $1037.3$ | $1068.8$ | $21.38$ | $0.6240$ | $0.0499$ | $0.0311$ | $0.0799$ | $0.1000$ | $1.605$ |

($T_{\rm cls} = \mathbb E_Y\sum_j|S_j|$, the class-wise triangle inequality. $\sum|B|/\mu = 0.4888$
reproduces section 256's $0.490$ and 258's $0.4897$ at $10^8$.)

**P2 holds.** With $n_j \approx s_jP$, $\mathrm{rms}_j \approx A'\bar k/j$ and
$s_j \approx 2c_{\rm sh}/\bar k$ (section 258),
$$\frac{T_{\rm cls}}{\sum|B|} \;\approx\; \frac{\sqrt{2c_{\rm sh}P\bar k}\,\ln(\bar k/2)}{2c_{\rm sh}P\ln(\bar k/2)} \;=\; \sqrt{\frac{\bar k}{2c_{\rm sh}P}},$$
which with $c_{\rm sh} = 1.25$ gives $0.1345$ at $10^8$ against the measured $0.1307$ and
$0.0894$ at $10^{10}$ against $0.0799$; my registered form (written without $c_{\rm sh}$) gives
$0.1504$ and $0.1000$, inside the registered factor $1.5$ at every scale.

**The consequence, registered in advance and confirmed.** $\bar k \asymp Y^{1/6}$ and
$P \asymp Y^{1/3}$, so
$$T_{\rm cls}/\mu \;\asymp\; \ln K_0 \cdot Y^{-1/12} \;\longrightarrow\; 0 .$$
Per-class square-root cancellation is therefore **not merely sufficient for 48: it clears the
$\omega(\log K_0)$ target of section 256 by a power $Y^{1/12}$.** Measured, $T_{\rm cls}/\mu$ falls
$0.0830 \to 0.0499$ from $10^6$ to $10^{10}$ ($-40$ %, registered $-20$ to $-30$ %), while the
trivial bound $\sum|B|/\mu$ *rises* $0.3517 \to 0.6240$.

**The classes are the right decomposition, and that is the problem.** $T_{\rm cls}/\mathrm{rms}\,C_{\rm nar}$
is only $1.10 \to 1.61$: the class-wise triangle inequality throws away at most $60$ % of the truth,
so essentially *all* the cancellation in $C_{\rm nar}$ already lives inside the classes (random signs
across $\le 6$ classes would cost $\sqrt6 = 2.45$). The decomposition loses nothing — and adds nothing,
because $R_j = 1$ says each class is the same random walk the whole sum already was (section 252).

**P4 holds.** $\sup_Y T_{\rm cls}/\mu = 0.1444$ at $10^8$, $2.26\times$ its mean (registered $<3$);
$\sup_Y|C_{\rm nar}|/\mu = 0.112$ (registered $<0.6$). No sampled $Y$ comes near the trivial bound.

## 4. Why it is not provable this way (P3): the dominant class inherits the global spacing

`freq.py`, frequencies $\nu_\theta = 2\sqrt L$, $L = n + j/k$ (sections 248, 250; the phase is exactly
linear in $u = \sqrt Y$), medians over $100$ and $40$ random $Y$.

| $Y$ | global min gap | $\div\,Y^{-1/3}$ | class $1$ | class $2$ | class $3$ | class $4$-$5$ | class $6$-$9$ | class $10+$ |
|---|---|---|---|---|---|---|---|---|
| $10^8$ | $2.567\cdot10^{-3}$ | $1.191$ | $\mathbf{1.000}$ | $3.724$ | $2.863$ | $1.216$ | $1.235$ | – |
| $10^{10}$ | $4.995\cdot10^{-4}$ | $1.076$ | $\mathbf{1.000}$ | $3.407$ | $3.070$ | $1.232$ | $1.167$ | $1.175$ |

(entries after the second column are min-gap ratios to the global min gap.)

**The global minimal gap is attained inside the $j_{\min} = 1$ class, exactly, at both scales** — the
extreme case of the registered $[0.5, 2]$. That class carries $55.4$ % ($10^8$) and $38.0$ %
($10^{10}$) of $\sum|B|$ and $45$ % of $T_{\rm cls}$. Section 248's gap bound $\ge Y^{-1/3}$ is itself
attained to within $8$–$19$ %.

**P3's second clause fails:** the ratio does **not** grow with $j$. It peaks at $j = 2, 3$
($3.4$–$3.7$, $2.9$–$3.1$) and falls back to $1.17$–$1.23$ for $j \ge 4$, because the large-$j$
classes hold many more passages ($171$–$240$ at $10^{10}$) and so contain near-coincidences of their
own. There is no class with both a large mass share and a better spacing.

**P6 holds.** The passage starts inside a class are not an arithmetic progression: the coefficient of
variation of their gaps is $0.93$–$4.83$ per class (global $1.330$ at $10^8$, $1.554$ at $10^{10}$),
i.e. clustered, above the Poisson value $1$ — no Poisson summation or van der Corput in a regular
variable is available per class.

**Consequence (this is the verdict).** For each class the diagonal large sieve over
$u \in [U, 2U]$, $U = Y^{1/2}$, gives $\int|S_j(u)|^2\,du \ll (U + \Delta^{-1})Q_j = U\,Q_j$ since
$\Delta^{-1} \asymp Y^{1/3} \ll U$ (section 248): **$R_j = 1$ is not only an observation, it is a
theorem in mean square over $u$.** What the class decomposition would have to add is the passage from
mean square to pointwise, and it adds nothing, because by P3 the dominant class has exactly the
global frequency spacing: the same moment cap $s \le 3/2$ of section 248 applies verbatim per class,
and section 250 proved that cap sharp for any method blind to the weight phases. The logarithm of
section 256 is **reducible in truth and irreducible by this decomposition.**

## 5. h214's overlap test (P5): damping and the van der Corput saving trade, they do not compound

`diffk.py`, column level, $\psi(\alpha) - \psi(\alpha+b) = \frac2\pi\sum_m \frac1m\sin(\pi mb)\cos(2\pi m(\alpha + b/2))$,
coefficients $c_m = \frac{2}{\pi m}|\sin(\pi mb)| \approx \min(2/\pi m,\, 2b)$; $m \in \{1,2,3,4,6,8,12,16,24,32\}$;
$120$ and $50$ random $Y$. Absolute $\ell^1$ masses here are per column and are *not* comparable with
the passage-level $0.19\mu\ln K_0$; only shares and ratios are.

| $Y$ | $\bar b$ | $1/\bar b$ | $K_0$ | $m\!=\!1$ share, differenced | undifferenced | $1/\ln(1/\bar b)$ |
|---|---|---|---|---|---|---|
| $10^8$ | $0.04596$ | $21.8$ | $24.7$ | $0.1564$ | $0.3855$ | $0.3247$ |
| $10^{10}$ | $0.02107$ | $47.5$ | $53.1$ | $0.1219$ | $0.3855$ | $0.2591$ |

**P5's numeric clause fails** (measured share is $2.08$ and $2.13$ times below the registered
$1/\ln(1/\bar b)$, outside the registered factor $2$) **and its conclusion is strengthened**: clearing
$m = 1$ removes only $12$–$16$ % of the differenced $\ell^1$ mass, so it buys a constant, not the
logarithm.

The overlap question itself, with $\mathrm{ratio}_m = \mathrm{rms}_Y|W_m|/\ell^1_m$:

| $Y$ | $\mathrm{ratio}_1$ undiff. | $\mathrm{ratio}_{m\ge2}$ undiff. | factor | $\mathrm{ratio}_1$ diff. | $\mathrm{ratio}_{m\ge2}$ diff. | factor |
|---|---|---|---|---|---|---|
| $10^8$ | $0.00054$ | $0.01042$ | $\mathbf{19.29}$ | $0.00094$ | $0.00501$ | $\mathbf{5.33}$ |
| $10^{10}$ | $0.00013$ | $0.00277$ | $\mathbf{20.83}$ | $0.00033$ | $0.00107$ | $\mathbf{3.22}$ |

**They trade.** The undifferenced $m = 1$ saving is $19.3$ and $20.8$, reproducing section 255's
$13$–$26\times$ independently. After differencing it is $5.33$ and $3.22$: differencing improves the
$m \ge 2$ harmonics by about $2\times$ while making $m = 1$ *worse* by $1.74\times$ and $2.5\times$
($\ell^1$ damped to $0.287$ and $0.132$, but the signed sum only to $0.497$ and $0.325$). The damping
and the van der Corput saving exploit the same low-$m$ regularity, so applying both recovers less
than either promises. h214's question is answered: **no compounding.**

## 6. Registered scoring

P1 holds (two excursions, both in the $j_{\min}\ge10$ class, and the $10^8$ depression is my own
sampling-width artefact; bias clause holds everywhere, $|t| \le 2.09$). P2 holds at every scale.
P3 first clause holds in its extreme form ($1.000$), **second clause fails** (no growth in $j$).
P4 holds. **P5's numeric clause fails by a factor $2.1$**, conclusion strengthened; the overlap test
returns "trade". P6 holds.

## 7. Next

1. The one live anomaly: $R_{10+} = 0.727 \pm 0.040$ and $0.777 \pm 0.044$ at $10^9$ and $10^{10}$
   ($6.8$ and $5.1$ standard errors below the null) while every small-$j$ class sits at $1$. If real,
   the far-from-rational classes have internal structure the near-rational ones lack. They carry
   $2$–$11$ % of the mass, so this cannot close 48 by itself, but it is the only place today where
   the data leave the random-sign null. One run at $10^{11}$ with the $20$ % window decides it.
2. The obstruction is now named in its sharpest form: a pointwise bound for the $j_{\min} = 1$ class,
   whose frequencies *are* the globally worst-spaced ones. Any attack must break the
   mean-square-to-pointwise step of section 248, not the decomposition.
3. Untouched: section 258's item B (the Raabe collapse carrying the $\approx1$-cycle drift
   $\ell\delta \approx q\|k\beta'\|$), which remains the only object in the chain without an explicit
   $K_0$.
