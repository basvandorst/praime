# h212 — the Erdős–Turán / $\omega(1)$ reduction of section 252: false as displayed, and its corrected form re-imposes the $K_0$ wall

Registered 14:13:21 UTC, 26 Dec 2026 (`PREDICTION.txt`, `REGISTERED.sha256`); runs 14:15–14:50 UTC.
Scripts written here: `counter.py` (P1), `harm.py` (the harmonics and the passage diagnostics),
`pick.py` (the structured $Y$-samples), `analyse.py`, `collapse.py`, `collapse_hi.py`.
Data: `counter.json`, `pick.json`, `h_{strided,consec,heavy,light,squares,ap,1e10}.json`, `ana.json`,
`coll5000.json`, `coll_hi.json`, `ys_*.txt`.

Inputs taken as given: sections 247–252 and 254 of `../../notes/GAP_25DEC.md`; Proposition 4.2 of
`../../notes/THEOREM_N_26DEC.md` as corrected by h202. Labels, minimiser and the narrow cut
$k > k_1 = 0.44\gamma^{-1/6}$ exactly as in `../h205/window.py`. Blocks: $Y = 10^8$, $X = 5000$
($\eta = 0.128$, the top block, $x$ up to $\sqrt Y$) and $Y = 10^{10}$, $X = 41\,975$ ($\eta = 0.111$).

## 1. (P1) The inequality displayed in section 252 is false

Section 252 and h209 §6 display, for $w \ge 0$,
$$\Bigl|\sum_\theta w\,e(\phi)\Bigr| \;\ll\; \frac{\sum w}{R} \;+\; \sum_{r=2}^{R}\frac1r\Bigl|\sum_\theta w\,e(r\phi)\Bigr|,$$
i.e. it bounds the **first** harmonic by the higher ones. No such inequality exists. **Counterexample:** the
weighted point set with density $1 + \cos(2\pi\phi)$ has
$\widehat w(1) = \tfrac12 W$ and $\widehat w(r) = 0$ for every $r \ge 2$, so the left side is $W/2$ and the
right side is $W/R$ — a ratio $R/2$, unbounded in $R$. Realised discretely (`counter.py`, inverse-cdf
sampling, $P$ points):

| $P$ | $170$ | $1000$ | $10^4$ | $10^5$ |
|---|---|---|---|---|
| $\bigl\|\sum e(\phi)\bigr\|/P$ | $0.5009$ | $0.4966$ | $0.4928$ | $0.4999$ |
| $\max_{2\le r\le 8}\bigl\|\sum e(r\phi)\bigr\|/P$ | $0.0983$ | $0.0446$ | $0.0081$ | $0.0048$ |
| LHS / RHS at $R = 8$ | $\mathbf{2.286}$ | $\mathbf{2.878}$ | $\mathbf{3.626}$ | $\mathbf{3.832}$ |

at $P = 170$, the realised passage count. The ratio rises to the continuous value $4.0$ and grows like
$R/2$. (Control: a uniform set has both sides at the $P^{-1/2}$ level, $0.067$ and $0.114$ at $P = 170$.)
**P1 confirmed.** Erdős–Turán bounds a *discrepancy* — equivalently a sum of a bounded-variation
function — never a single exponential sum, and its harmonic sum starts at $r = 1$, which is the object
on the left.

## 2. (P2) The corrected reduction, and what it costs

$C_{\rm nar} = \sum_{x\ \rm narrow}\psi(t_x)$, $t_x = \alpha_x - a_x$, is a **sawtooth sum over $N$ points
with unit weights** (`../h205/window.py`), so the valid truncation is Vaaler's:

**Lemma 6 (the reduction, corrected).** With $W_r = \sum_{x\ \rm narrow}e(r\,t_x)$ and any $R \ge 1$,
$$|C_{\rm nar}| \;\le\; \frac{N}{R+1} \;+\; \sum_{r=1}^{R}\Bigl(\frac1{\pi r} + \frac1{R+1}\Bigr)|W_r| .$$
Both terms bind. The first is $o(\mu)$ only for $R \gg N/\mu$; the second then needs
$\max_{r \le R}|W_r| = o(\mu/\ln R)$. Checked numerically on both configurations of §1 (`counter.py`,
`vaaler_check`: holds with room in all four cases).

Two consequences, and they are the point of this note.

**(i) $N/\mu$ is the $K_0$ wall in a fifth coordinate.** The point-level trivial bound is $N$, the target
is $\mu$, and

| sample | $N$ | $\mu$ | $N/\mu$ | $K_0$ | $(N/\mu)/K_0$ |
|---|---|---|---|---|---|
| $10^8$, strided | $4204$ | $225.2$ | $18.686$ | $24.666$ | $0.758$ |
| $10^8$, consecutive | $4202$ | $215.0$ | $19.544$ | $24.662$ | $0.793$ |
| $10^{10}$, strided | $36\,583$ | $1053.5$ | $34.732$ | $53.134$ | $0.654$ |

So before the route says anything it must recover a factor $\asymp K_0 = 1.1447\,Y^{1/6}$ — exactly the
wall of sections 234, 248, 251 and 254. The harmonic count is forced to $R \gg K_0$, **a power of $Y$,
not "any $R \to \infty$ however slow"**.

**(ii) The needed input is square-root cancellation, not $\omega(1)$.** Combining,
$\max_{r\le R}|W_r| = o\bigl(N/(K_0\ln K_0)\bigr)$: a *power* saving $Y^{1/6+\varepsilon}$ over the trivial
bound $N$, at each of $\asymp K_0$ harmonics. Section 252's accounting — "48 needs only an unbounded
saving, not a power and not square-root cancellation" — is correct at the **passage** level, where the
trivial bound is $\sum_\theta|B_\theta| \approx 0.42\mu$; the Erdős–Turán route works at the **point**
level, where the trivial bound is $19$–$35$ times larger. The two accountings are incompatible: the
reduction gives away the factor $K_0$ that the passage decomposition supplies for free.

What the truth does: $|W_r| = (0.66$–$0.76)\sqrt N$ uniformly in $r$ (mean over $r \ge 2$: $0.2192\mu$ at
$10^8$, $0.1203\mu$ at $10^{10}$, against $\sqrt N/\mu = 0.288$ and $0.182$) — square-root cancellation
over the points. Feeding the **measured** harmonics back into Lemma 6 and optimising over
$R \in \{8,\dots,2048\}$ gives

| sample | strided $10^8$ | consecutive | heavy | light | squares | AP | $10^{10}$ |
|---|---|---|---|---|---|---|---|
| best bound $/\mu$ | $0.791$ | $0.715$ | $0.879$ | $0.778$ | $0.837$ | $0.760$ | $\mathbf{0.430}$ |
| worst $Y$ in sample | $1.47$ | $0.733$ | $1.373$ | $1.264$ | $1.497$ | $1.421$ | $0.81$ |

— a constant fraction of $\mu$, not $o(\mu)$, at these $Y$. It does tend to $0$, but only as
$K_0\ln K_0/\sqrt N$; at the top of the band $N \asymp \sqrt Y$, so the margin is
$Y^{1/6-1/4+\varepsilon} = Y^{-1/12+\varepsilon}$, a power, which is why the bound falls from $0.79$ to
$0.43$ over two decades. **P2 confirmed** (the two objects differ by $\ge 30$ % at $6$ of $r = 1..8$;
the passage form $V_r = \sum_\theta e(rc_0)G_r$ reproduces $W_r$ to $3.6$ % of $N$ — but that is
$0.51$–$0.69$ in units of $\mu$, i.e. the Proposition 4.2 phase correction $q(x)$ h202 insisted on
keeping is worth more than the answer; see §5).

## 3. (P3) The harmonics: flat in $r$, with $r = 1$ anomalously small

$|W_r|/\mu$, mean over the sample (strided $10^8$, $200$ values; $10^{10}$, $40$ values):

| $r$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | mean $r\ge2$ | sup over all $r \le 16$ |
|---|---|---|---|---|---|---|---|---|---|---|
| $10^8$ | $0.0142$ | $0.1789$ | $0.1983$ | $0.1987$ | $0.1735$ | $0.1920$ | $0.1701$ | $0.1870$ | $0.2192$ | $0.954$ |
| $10^{10}$ | $0.0046$ | $0.0444$ | $0.1419$ | $0.1086$ | $0.1293$ | $0.1252$ | $0.1448$ | $0.1080$ | $0.1203$ | $0.317$ |

**P3 fails on its growth clause, in an informative direction:** $r = 1$ is smaller than the rest by a
factor $13$ at $10^8$ and $26$ at $10^{10}$, and $r \ge 2$ is flat. The first harmonic of
$\{Y/x\}$ is the one with a genuine van der Corput saving in the $x$-sum (the $r$-th has derivative
$rY/x^2$, so the saving degrades with $r$); from $r = 2$ on the harmonics sit at the random
$\sqrt N$ level. No divisor resonance at $r$ divisible by a $k \in (k_1, K_0]$ is visible in the mean
(the predicted local maxima are absent; the one outlier, $r = 7$ at $0.398$ in the consecutive sample, is
a single correlated window, see §4).

## 4. (P4) The known exceptional set is **not** the obstruction

Five structured families at $10^8$, $X = 5000$, against the strided control (`pick.py`; divisor counts
verified against `sympy.divisor_count` exactly — $744, 740, 732$ for the heavy top three and $10, 10, 10$
for the light, with $d(100\,245\,600) = 720$ and $62$ band divisors):

| sample | mean $\|W_r\|/\mu$, $r\ge2$ | sup over $r \le 16$ | rms $C_{\rm nar}$ | vs control |
|---|---|---|---|---|
| strided (control) | $0.2192$ | $0.954$ | $10.84$ | — |
| divisor-heavy, $d(Y-1)+d(Y)+d(Y+1)$ top $60$ | $0.2325$ | $0.712$ | $17.30$ | $\times 1.06$ |
| divisor-light, bottom $60$ | $0.2215$ | $0.660$ | $11.35$ | $\times 1.01$ |
| perfect squares $Y = m^2$ ($u \in \mathbb Z$) | $0.2237$ | $0.933$ | $11.05$ | $\times 1.02$ |
| AP, step $720\,720$ | $0.2209$ | $1.123$ | $11.00$ | $\times 1.01$ |
| consecutive | $0.1939$ | $0.416$ | $4.60$ | $\times 0.88$ |

**P4 holds.** Even the extreme of Lemma E1's set — $Y$ adjacent to a number with $720$ divisors and $62$
band divisors — raises the mean harmonic by $6$ % and *lowers* the supremum; the most structured sparse
set of $u$ available, $u$ exactly an integer, is indistinguishable from the control ($\times1.02$). The
sum itself is $1.6\times$ larger on the heavy set (rms $17.3$ against $10.8$) while its harmonics are not:
the divisor structure moves $C_{\rm nar}$ through the *weights*, not through equidistribution of the
phases. So assumption (a) of section 252 is answered: a pointwise harmonic bound is not blocked by the
known exceptional set, and no sparse structured set of $u$ we can name is worse than a random one.
(The consecutive sample is $200$ values inside one correlation length $c'Y^{1/3} = 321$ and is quoted
only as the control for 247/252's caveat: its rms is $0.34\sqrt P$ against the strided $0.80\sqrt P$.)

## 5. (P5) The full-period collapse: refuted as stated, exact in its corrected form

**Refuted as predicted:** only $1.4$–$5.9$ % of narrow passages have $|I| = k$ and $9$–$17$ % have
$\bigl||I| - k\bigr| \le 2$ (predicted $\ge 50$ % and $\ge 90$ %). Passages cover
$|I|/k = 2.51$ ($10^8$) and $3.00$ ($10^{10}$) periods on average, $q = \lfloor|I|/k\rfloor = 4.02$ in the
mean over passages.

**Corrected form, and it is an exact identity.** Raabe's distribution relation
$\sum_{i<k}\psi(z + i/k) = \psi(kz)$ applies once per complete period, and $x \mapsto -jx \bmod k$ is a
bijection of residues for $(j,k) = 1$, so for the idealised phases
$$\sum_{x \in I}\psi(c_0 - jx/k) \;=\; q_\theta\,\psi(k_\theta c_0) \;+\; (\text{partial-period tail}),
\qquad q_\theta = \lfloor |I_\theta|/k_\theta\rfloor .$$
Verified to machine precision: the residual of this identity over $200$ values of $Y$ and $36\,600$
passages has maximum $1.5\cdot10^{-9}$ (`collapse.py`). The collapsed term **dominates**: rms
$46.95$ against the idealised sum's $47.87$, correlation $0.997$, the partial-period tail only $3.81$
(8 %). So the idealised narrow sum is, to $8$ %, a sawtooth sum over the phases
$k\,c_0 = 2\sqrt{Y\,k\,(nk+j)}$ — a one-parameter square-root phase in the single integer $k(nk+j)$,
where van der Corput's method does apply.

**But the idealisation is where the answer is lost.** rms(ideal) $= 47.87$ against
rms$(C_{\rm nar}) = 10.84$, correlation only $0.393$: dropping Proposition 4.2's phase correction $q(x)$
costs $4.4\times$ the quantity being computed. Restricting to h202's safe range $k \ge 0.39K_0$ changes
nothing at all — byte-identical output (`coll_hi.json`) — because **the narrow cut is that range**:
$k_1 = 0.44\gamma^{-1/6}$ against $0.39K_0 = 0.4464\gamma^{-1/6}$, a $1.5$ % difference that excludes no
passage. The $4.4$ is h202's own relative error $22|m|\gamma^{1/3} = 2.04$ at $m = 1$,
$\gamma = 8\cdot10^{-4}$: the measurement confirms that bound is tight, not pessimistic. The collapse is
therefore an exact reformulation of the **model**, not yet of Theorem N.

## 6. (P6) Dilation gives nothing at a single $u$: assumptions (a) and (c) are one assumption

Under $\nu \mapsto r\nu$ both the minimal gap and the range scale by exactly $r$, so the normalised
minimal gap is $r$-invariant. Measured at $Y = 10^8$, $X = 5000$:

| $r$ | 1 | 2 | 4 | 8 | 16 |
|---|---|---|---|---|---|
| $\Delta_r$ | $0.003427$ | $0.006854$ | $0.013707$ | $0.027415$ | $0.054830$ |
| $\Lambda_r$ | $1.884092$ | $3.768185$ | $7.536370$ | $15.072739$ | $30.145479$ |
| $\Delta_r/\Lambda_r$ | $0.001819$ | $0.001819$ | $0.001819$ | $0.001819$ | $0.001819$ |

identical to six digits. **P6 confirmed**, and with it the structural statement: no spacing, large-sieve
or well-separation argument can gain anything from passing to a higher harmonic at a *single* $u$, because
such arguments see only $\Delta/\Lambda$. Every spacing gain needs an average over $u$. Section 252's
assumptions (a) "one $u$ at a time" and (c) "all harmonics at once" are therefore **not two assumptions
but one**: (c) has no content beyond (a). The $r$-dilation lever of the directive is void at a single $u$,
and the logarithm one hoped for is not reachable this way.

## 7. Verdict

**Blocked, with the reduction repaired and two assumptions closed.**

1. The inequality of section 252 is **false** (ratio $R/2$, measured $2.29 \to 3.83$). The correct
   reduction is Vaaler's truncation of the sawtooth over the narrow point set, Lemma 6.
2. The repaired reduction **re-imposes the $K_0$ wall**: $N/\mu = 18.7, 19.5, 34.7 = (0.65$–$0.79)K_0$
   forces $R \gg K_0$ harmonics and an input $\max_{r\le R}|W_r| = o(N/(K_0\ln K_0))$ — a power saving
   $Y^{1/6+\varepsilon}$, i.e. square-root cancellation over the points, not the $\omega(1)$ of section 252.
   With the measured harmonics the route's own best bound is $0.79\mu$ ($10^8$) and $0.43\mu$ ($10^{10}$),
   approaching $0$ only like $Y^{-1/12+\varepsilon}$ at the top of the band. **The $\omega(1)$ accounting
   and the Erdős–Turán framing are incompatible: the first lives at the passage level, the second throws
   the passage decomposition away.**
3. Closed, in the useful direction: the known exceptional set is **not** the obstruction (P4, five
   families, including $d = 720$ neighbours and $u \in \mathbb Z$, all within $6$ % of the control), and
   dilation is void at a single $u$, so (a) and (c) are one assumption (P6).
4. New and exact: the Raabe collapse, residual $1.5\cdot10^{-9}$, with $q_\theta$ complete periods and an
   $8$ % tail — the idealised narrow sum is a sawtooth over $2\sqrt{Y\,k(nk+j)}$. Its distance from
   $C_{\rm nar}$ is $4.4\times$ the answer, and that distance is exactly h202's $22|m|\gamma^{1/3}$.

**Next attack, in order.** (1) The $\omega(1)$ saving must be sought where the trivial bound is $0.42\mu$:
at the passage level, on $\sum_\theta B_\theta$. The one exact handle there is now the Raabe collapse, so
the hypothesis to register is *the collapse carrying the phase correction*: replace $c_0 - jx/k$ by the
true $t_x$ inside the period sum and ask what survives of
$\sum_\theta q_\theta\psi(k_\theta c_0)$ — a one-parameter square-root phase where van der Corput is
available and $K_0$ does not obviously appear. (2) Since (a) is the only live assumption, price exactly
what an average over a density-zero set of $u$ would buy — 247 and 249 priced intervals only, and P4 says
no named sparse set is bad. (3) Idea 16 in its bilinear form remains the lever of record (needed gain
$Y^{1/3}$, of which dispersion over $Y$-blocks supplies $Y^{1/6}$, section 251).

**Registered scoring.** P1 confirmed; P2 confirmed (both clauses); P3 **fails** on the growth clause
($r = 1$ smaller by $13$–$26\times$, not within a factor $3$) and on the predicted divisor resonances
(absent); P4 holds on every clause; P5 **refuted as stated** (full-period fraction $0.014$–$0.059$ against
$\ge 0.5$), its corrected form exact; P6 confirmed to six digits. Score **47**.
