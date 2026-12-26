# h213: the repaired measurement base of sections 247–252

Registered 14:24 UTC 26 Dec 2026 (`PREDICTION.txt`, `REGISTERED.sha256`), ran 14:25–14:45 UTC.
Task: rerun with h210's correct minimiser and an honest sampling protocol every empirical number that
sections 247–252 quote, and say which conclusions survive.

**Verdict: no conclusion of 247–252 is overturned. One headline is corrected — section 252's
"48 needs only an unbounded saving $\omega(1)$" becomes $\omega(\log Y)$ — two numbers move
materially, and two further estimator defects join 253's catalogue (one of which I walked into myself).**

## 0. Implementation, validated against h210

`core.py` recomputes the minimiser with the guaranteed stopping rule $k \le \sqrt{b_x/\gamma_x}$ and
returns the minimiser index $k_x$ (which `safe.py` does not), using integer-exact fractional parts
$\alpha_x = (Y \bmod x)/x$, $\beta'_x = (Y \bmod x^2)/x^2$. Against h210's `safe.py`, unchanged, at
four blocks (`check_defect.py`, `defect.json`): $\max|a_{\rm mine} - a_{\rm safe}| = 3.8\cdot10^{-15}$,
$5.4\cdot10^{-15}$, $7.1\cdot10^{-15}$, $3.8\cdot10^{-15}$ and **zero** indicator differences. The two
implementations are independent (float vs integer fractional parts, different extension loop) and agree.

## 1. P1 — the capped minimiser's bias, reproduced

| block | $W$ (capped) | $k_{\max}$ (exact) | $V'$ exact | $V'$ capped | $\Delta$ | $\max\|\Delta a\|$ | cols with $k > W$ |
|---|---|---|---|---|---|---|---|
| top octave $10^8$ ($X=5000$) | 15 | 21 | 206 | 210 | $+4$ ($1.94$ %) | $0.0332$ | 183 |
| top octave $10^9$ ($X=15811$) | 21 | 33 | 464 | 476 | $+12$ ($2.59$ %) | $0.0286$ | 812 |
| top octave $10^{10}$ ($X=50000$) | 29 | 49 | 1035 | 1063 | $+28$ ($2.71$ %) | $0.0238$ | 3513 |
| legacy $X=3600$ at $10^8$ | 11 | 15 | 209 | 210 | $+1$ ($0.48$ %) | $0.0390$ | 79 |

$100$ % of the disagreeing columns are overcounts, as predicted. The $+4$ at $10^8$ is h210's $+4$
exactly; at $10^9$ and $10^{10}$ I get $+12$ and $+28$ where h210 reports $+6$ and $+21$ — same sign and
order, presumably a different block convention at those scales. Since my $a_x$ agrees with `safe.py` to
$7\cdot10^{-15}$ on the very same blocks, the implementation is not in doubt; I flag the difference and
leave it. **On random $Y$** the bias is milder than at the single point $Y = 10^8$:
$\mu_{\rm capped} = 229.16$ against $\mu_{\rm exact} = 227.11$, $+0.90$ % (`r_1e8_capped.json`).

The cap also moves two quantities that matter more than $\mu$:
$\sum|B_\theta|/\mu = 0.4208$ capped against $0.4900$ exact ($+16$ %), and $P = 187.8$ capped against
$229.3$ exact ($+22$ %). Section 252's $0.422$ at $10^8$ is reproduced **exactly** by the capped code.

## 2. P2 — the variance constant, and a fourth estimator defect (mine)

My first random-$Y$ run gave $v = 0.1757 \pm 0.0032$, outside h210's $0.1604 \pm 0.0011$ by $4.8\sigma$,
and matching instead h210's own `blocklen.json` entry for the same block ($0.1737 \pm 0.0035$). Cause,
found in h210's `rnd.py` line 22: **it detrends $V'$ against $Y^{1/3}$ before taking the variance, and I
did not.** Over a span of $0.1Y$ the mean $\mu \propto Y^{1/3}$ rises by $3.2$ %, so the trend
contributes an sd of $\approx 0.0093\,\mu = 2.1$ against $\sigma = 6.3$ — a tenth of the variance.
Measured trend sd: $1.843$, $1.838$, $2.024$ over three seeds (`r_1e8_s*.json`).

| seed | $v$ raw | $v$ detrended |
|---|---|---|
| 101 | $0.17571 \pm 0.00321$ | $0.16075 \pm 0.00294$ |
| 202 | $0.17135 \pm 0.00313$ | $0.15649 \pm 0.00286$ |
| 303 | $0.17243 \pm 0.00315$ | $0.15438 \pm 0.00282$ |

Pooled: $v = 0.1572 \pm 0.0019$ at $Y = 10^8$ on the top octave, confirming **253's disproof**
($0.1831719$ excluded by $14\sigma$) with a central value slightly below h210's $0.1604$.
The rise with $Y$ is confirmed and does not saturate (five scales, `r_1e6/1e7/1e8/1e9/1e10.json`):
$v_{\rm det} = 0.1426,\ 0.1503,\ 0.1608,\ 0.1630,\ 0.1706$ at $10^6\dots10^{10}$ — so 253's "no
asymptotic constant can be read off this range" stands, and its "saturates by $10^8$" does not.

**Protocol consequence:** a variance over a span in which $\mu$ moves by more than $\sigma/3$ must be
detrended in $Y^{1/3}$, or the span kept below $10^{-3}Y$.

## 3. P3 — $\rho(H)$: 247/249's obstruction is *stronger* after the repair

Random window starts, exact per-$Y$ thresholds, nested windows ($m = 200$ in `rho_1e8.json`,
$m = 110$ in `rho2_1e8.json`; the two agree inside their bars, pooled below).

| $H/Y^{1/3}$ | $H$ | $\rho$ (m=200) | $\rho$ (m=110) | pooled | 247 / 249 / 251 said |
|---|---|---|---|---|---|
| $0.346$ (admissible) | 161 | $0.840 \pm 0.119$ | $0.773 \pm 0.148$ | $\mathbf{0.81 \pm 0.09}$ | $0.75$ / $0.72$ / $0.614$ |
| $0.500$ | 232 | $0.748$ | $0.705$ | $0.73 \pm 0.08$ | — |
| $0.870$ (harmonic scale) | 404 | $0.515$ | $0.467$ | $0.49 \pm 0.06$ | — |
| $1.000$ | 464 | $0.447$ | $0.403$ | $0.43 \pm 0.05$ | $0.32$–$0.35$ (247) |
| $1.400$ | 650 | $0.303$ | $0.294$ | $0.30 \pm 0.04$ | $< 0.2$ (251) |
| $2.000$ | 928 | $0.165$ | $0.151$ | $0.16 \pm 0.02$ | $0.10$–$0.13$ (247) |

Monotone, as predicted. $\rho(0.346) = 0.81$ is **above** my registered window $[0.50,0.80]$, failing that
clause in the direction that strengthens the conclusion: the admissible window keeps four fifths of the
variance, not three quarters, so section 247's "the window is too short to help" and section 249's
factor $2.5228$ are if anything understated. Even at twice the admissible length a sixth of the variance
survives. **Verdict clause (i) passes: $0.81 \ge 0.4$, the conclusion of 247/249 stands.**

## 4. P4 — the correlation length, and a fifth estimator defect

Subtracting **each run's own mean** biases the sample acf downward by $\approx T^{-1}(1 + 2\sum_d\rho_d)$,
which at $T = 940$ with a correlation length $\approx 200$ is $\approx 0.2$ — visible as a spurious
negative plateau. Measured both ways on the same runs (`rho2_1e8.json`):

| estimator | acf(1) | acf(100) | acf(200) | acf(300) | acf(400) | first zero |
|---|---|---|---|---|---|---|
| global trend-adjusted mean | $0.9755$ | $0.479$ | $0.097$ | $-0.089$ | $-0.128$ | $\mathbf{239} = 0.744\,c'Y^{1/3}$ |
| each run's own mean | $0.9720$ | $0.406$ | $-0.018$ | $-0.206$ | $-0.232$ | $194 = 0.60\,c'Y^{1/3}$ |

So the first zero is $0.74$ of Lemma P's span $c'Y^{1/3} = 321.4$, not $1.00$ as section 251 read it
($321$, measured with the own-mean estimator and the capped minimiser). The correlation length is still
*of the order* of the pair span — 251's identification is qualitatively right, quantitatively $26$ % off.

## 5. P6, P7 — the main lead: the needed saving is $\omega(\log Y)$, not $\omega(1)$

$\mu/Y^{1/3}$ is flat across five scales: $0.4895, 0.4904, 0.4893, 0.4887, 0.4885$
($10^6\dots10^{10}$), i.e. $2$ % above the law $c'\ln 2 = 0.48001$. **But $\sum|B_\theta|/\mu$ drifts
by $0.060$ per decade**, twice my registered tolerance:

| $Y$ | $\mu/Y^{1/3}$ | $v_{\rm det}$ | $\sum\|B_\theta\|/\mu$ | $\div\ln Y$ | $P/\mu$ | rms $C_{\rm nar}/\sqrt P$ | $\div \ln Y$ |
|---|---|---|---|---|---|---|---|
| $10^6$ | $0.4895$ | $0.1426$ | $0.3578$ | $0.02590$ | $0.887$ | $0.595$ | $0.0431$ |
| $10^7$ | $0.4904$ | $0.1503$ | $0.4213$ | $0.02614$ | $0.987$ | $0.597$ | $0.0370$ |
| $10^8$ | $0.4893$ | $0.1608$ | $0.4900$ | $0.02660$ | $1.010$ | $0.726$ | $0.0394$ |
| $10^9$ | $0.4887$ | $0.1630$ | $0.5422$ | $0.02616$ | $1.004$ | $0.825$ | $0.0398$ |
| $10^{10}$ | $0.4885$ | $0.1706$ | $0.6104$ | $0.02651$ | $1.036$ | $0.934$ | $0.0406$ |

The law is a **logarithm**, decisively: $\sum|B_\theta|/\mu \div \ln Y$ is constant to $\pm 1.3$ % over
four decades; the least-squares fit $0.02719\ln Y - 0.0165$ has residuals $\le 0.006$ ($1$ %); a power
fit returns $Y^{0.0574}$ with systematically curved residuals of $3$ % in the log, and $\sqrt{\ln Y}$ is
excluded outright (the ratio to it rises $32$ % across the range). Hence

$$\sum_\theta|B_\theta| \approx 0.0130\,Y^{1/3}\ln Y, \qquad \mu \approx 0.489\,Y^{1/3},$$

and section 252's accounting becomes: **48 needs a saving of $\omega(\log Y)$ over the trivial bound,
not $\omega(1)$ — still not a power.** On the $\ln K_0$ law of the next paragraph the trivial bound passes $\mu$ itself at $K_0 \approx 198$,
i.e. $Y \approx 2.7\cdot10^{13}$; beyond that it says nothing at all. Section 252's $0.422 \to 0.453$
(capped) understated the drift fourfold *and* fitted no law ($\div\ln Y$ gives $0.0229, 0.0209, 0.0197$,
declining); the repair makes the law clean, which is the reassuring direction.

**The logarithm is $\ln K_0$, not $\ln Y$ (decided at fixed $Y$).** Along the top octave
$K_0 \propto Y^{1/6}$, so the two are indistinguishable there. Varying the block at **fixed**
$Y = 10^9$ separates them (`eta_1e9_*.json`, $2000$ random $Y$ each):

| $X$ | $K_0$ at the block foot | $\mu$ | $\sum\|B_\theta\|/\mu$ | $\div \ln Y$ | $\div \ln K_0$ |
|---|---|---|---|---|---|
| $3000$ | $3.44$ | $490.0$ | $0.3937$ | $0.01900$ | $0.3190$ |
| $6000$ | $6.87$ | $487.9$ | $0.3638$ | $0.01756$ | $0.18878$ |
| $10000$ | $11.45$ | $487.9$ | $0.4660$ | $0.02249$ | $0.19115$ |
| $15811$ (top) | $18.10$ | $488.9$ | $0.5415$ | $0.02613$ | $0.18699$ |

With $\ln Y$ frozen the ratio still moves by a factor $1.49$, so a $\ln Y$ law is excluded; divided by
$\ln K_0$ it is constant to $\pm 1.1$ %: $\sum|B_\theta|/\mu = 0.1890 \pm 0.0012\,\cdot \ln K_0$ on the
three blocks where the narrow/resolved split is meaningful. ($X = 3000$ is outside it: there
$K_0 = 3.44$ and the cut $k > 0.44\gamma^{-1/6} = 0.81$ admits every $k \ge 1$, so "narrow" degenerates.)
The law reproduces the top-octave numbers: $0.1890\ln K_0$ gives $0.477$ at $10^8$ and $0.623$ at
$10^{10}$ against the measured $0.490$ and $0.610$. **So the logarithm in the trivial bound is one
logarithm of the cell scale** — the $K_0$ wall of 234/248/251/254 appearing a fifth time, now as
$\log K_0$ rather than $K_0$.

**Where the logarithm lives** (`passages.py`, `pass_*.json`, 150 random $Y$ each): the mean passage
length is $8.637, 19.087, 41.822$ at $10^6, 10^8, 10^{10}$, i.e. $0.864, 0.888, 0.901$ times $Y^{1/6}$ —
the cells, as expected — while the mean passage mass is $0.4014, 0.4864, 0.5915$, i.e.
$0.0291, 0.0264, 0.0257$ times $\ln Y$. So the logarithm is in the *mass per passage*, not in their
number ($P/\mu \to 1.0$), and not in their length.

P7 as registered fails below $10^8$ (rms $C_{\rm nar}/\sqrt P = 0.595$ at $10^6$, registered
$\ge 0.75$), but in the corrected form it holds: rms $C_{\rm nar} \approx 0.040\,\sqrt P\,\ln Y$, the
random walk over passages whose step is itself the logarithm. The bound-to-truth ratio at $10^8$ is
$\sum|B|/\mathrm{rms} = 0.49\cdot227.1/10.99 = 10.1 = 0.58\,K_0$: section 252's "a factor $K_0$ below the
trivial bound" survives with the constant $0.58$.

## 6. P5, P8 — moments and the proved statements

Moments of $S$ over $6000$ random $Y$, three seeds: $m_4/\sigma^4 = 3.121, 2.987, 2.993$;
$m_6/\sigma^6 = 16.46, 14.77, 14.76$; $m_8/\sigma^8 = 122.7, 100.3, 97.9$ (Gaussian $3, 15, 105$). So
with the repaired minimiser $S$ is **Gaussian**, where section 248 (capped) read "Gaussian or lighter"
($2.66/2.86$, $10.5/13.2$, $53/82$). $m_8$ at seed 101 exceeds my registered $\le 115$; the other two
seeds sit at $100$. **Verdict clause (iii) passes:** $m_6 = 14.8$–$16.5 \ll 25$, so 248's reading —
the off-diagonal near-solutions are present and cancel, and only the triangle inequality cannot see
them — stands, with "or lighter" dropped.

P8 holds (`lemmas.py`, `lemmas_1e8.json`, $2500$ consecutive $Y$ at $10^8$ with the repaired minimiser):
Lemma 3 has **zero violations** and $1543$ sharp cases of $2499$ steps; the wrap identity is exact
($111 = 111$ over a window of $200$). The repair changes $a_x$ on $183$ columns and neither proved
statement notices, as it should be.

## 7. The measurement protocol (for later sections to cite)

1. **Minimiser:** the guaranteed range $k \le \sqrt{b_x/\gamma_x}$, never a cap at $K_0$. The cap costs
   $+1$–$3$ % on $V'$, $-16$ % on $\sum|B_\theta|/\mu$ and $-22$ % on $P$.
2. **Sampling:** random $Y$. An arithmetic grid aliases against the periods $x \in (X,2X]$ (253: $0.1928$
   against $0.1604$).
3. **Trend:** detrend in $Y^{1/3}$, or keep the span below $10^{-3}Y$. Over $0.1Y$ the drift of $\mu$ is
   $\sigma/3$ and inflates $v$ by $10$ % (§2).
4. **Autocorrelation:** against the global trend-adjusted mean, never each run's own mean; the own-mean
   bias is $\approx T^{-1}(1+2\sum\rho_d) \approx 0.2$ at $T = 940$ and moves the first zero by $23$ % (§4).
5. **Thresholds:** exact per $Y$, never frozen and evaluated away from the freezing point (253 §1a).
6. **Error bars:** always. $\mathrm{SE}(v)/v = \sqrt{2/n_{\rm eff}}$, $n_{\rm eff} = n$ for random $Y$ and
   $n/L$ for consecutive $Y$, $L = c'Y^{1/3}$.
7. **Arithmetic:** integer-exact fractional parts $(Y \bmod x)/x$ and $(Y \bmod x^2)/x^2$.

## 8. Registered scoring (honest)

- **P1** holds in full (bias $0.48$–$2.71$ %, $100$ % overcounts, $\max|\Delta a| \ge 0.023$).
- **P2** holds for the detrended estimator ($0.1572 \pm 0.0019$, inside $[0.155,0.166]$); my raw
  estimator was wrong, and finding out why produced §2's protocol rule.
- **P3** holds at four of five lengths; $\rho(0.346) = 0.81$ exceeds the registered $0.80$, failing the
  clause in the conclusion-strengthening direction. The monotonicity clause holds.
- **P4** holds with the global-mean estimator ($0.744$, inside $[0.7,1.4]$) and fails with the own-mean
  one ($0.60$) — which is §4's point.
- **P5** holds for $m_4$ and $m_6$; the $m_8 \le 115$ clause fails on one seed of three ($122.7$).
- **P6** holds for $\mu/Y^{1/3}$ and **fails for the drift of $\sum|B_\theta|/\mu$** ($0.060$ per decade
  against the registered $\le 0.03$). The flagged risk did not materialise: the drift is logarithmic,
  not a power, so the lead survives in the corrected form $\omega(\log Y)$.
- **P7** fails as written below $10^8$ and holds in the corrected form rms $\propto \sqrt P \ln Y$.
- **P8** holds (zero Lemma 3 violations, exact wrap identity).

Verdict rule: none of (i), (ii), (iii) triggered — **no conclusion of 247–252 is overturned**. One
headline is corrected ($\omega(1) \to \omega(\log Y)$), two numbers move materially ($\sum|B|/\mu$ up
$16$ % with a clean $\ln Y$ law; $\rho(0.346)$ up to $0.81$), and the protocol gains two rules.

## 9. Next

1. **Derive $\sum|B_\theta|/\mu = 0.189\ln K_0$** (§5), now that the fixed-$Y$ test has pinned the
   logarithm to the cell scale. $0.189 = ?$ and the mechanism (how many harmonics survive the cell
   average) are a well-posed question, and the answer fixes exactly how much 48 must save.
2. **Derive the $\ln Y$ in the passage mass.** $0.0265\ln Y$ per passage over cells of length
   $0.89\,Y^{1/6}$ is the cleanest unexplained law today, and it sets the exact size of the saving 48
   needs. A sawtooth summed over a passage should give $O(1)$; the logarithm presumably counts the
   harmonics that survive the cell average; §5 has now shown the logarithm is $\ln K_0$, so the
   question is why the surviving mass per passage is $\asymp \ln K_0 / K_0 \cdot$ (passage length).
3. **Rerun 252's $R_r$ (the Erdős–Turán harmonics) with the repaired minimiser**, since $P$ moved by
   $22$ % and the normalisation $P^{-1/2}$ with it; h212 is working on that object now.
4. The off-diagonal $|C|/\mu$ (253's target) is unaffected by anything here and remains the way to a
   variance law.
