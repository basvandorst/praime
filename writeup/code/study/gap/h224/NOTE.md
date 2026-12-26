# h224: the run law of section 264 is two populations, each obeying the random-walk law

Registered 22:47 UTC 26 Dec 2026 (`PREDICTION.txt`), addendum 22:57 UTC (`PREDICTION2.txt`, held-out
$10^{12}$), hashes in `REGISTERED.sha256`. Scripts: `crux.py`, `pops.py`, `split.py`, `mine.py`,
`heldout.py`, `laws.py`. Data: `crux.json`, `pops.json`, `split.json`, `h1e10.json`, `h1e12.json`,
`laws.json`, `m1e10.npz`, `m1e12.npz`.

## 0. The task and the answer in one paragraph

Section 264 measured $|B_{\rm run}| \propto \ell^{p}$ with $p = 1/3$ and read it as cancellation below
the random-sign law. The directive asked me to settle whether that is genuine run-level cancellation
or an inheritance from the passage masses. **It is neither.** The runs are two populations with a gap
between them, and *within each population the exponent is $1/2$* — the random-walk law exactly. The
pooled $1/3$ is the chord between a cloud at $(\ell \approx 10, |B| \approx 1)$ and a cloud at
$(\ell \approx 10^4, |B| \approx 10)$. Consequently 264's "below the random walk" reading is withdrawn,
and so is the parent's "inherited from the passage masses" reading, which cannot apply to the smaller
population because there a run *is* a single passage.

## 1. Definitions (as in `gap/h221/runs.py`)

$\psi_x = \psi(\alpha_x - a_x)$ on narrow columns ($k_x > 0.44\gamma_x^{-1/6}$); $\alpha_x = (Y \bmod x)/x$,
$\beta'_x = (Y \bmod x^2)/x^2$, $\gamma_x = Y/x^3$, $a_x = 1 - \min_{k\ge1}(k^2\gamma_x + \|k\beta'_x\|)$.
A **run** is a maximal $x$-contiguous stretch of narrow columns; a **passage** also fixes $(k,n,j)$.
Per run: $\ell$ (columns), $n_{\rm pass}$, $A_{\rm in} = \sum|B_{\rm pass}|$, $Q_{\rm in} = \sum B_{\rm pass}^2$,
$B_{\rm run} = \sum_{\rm run}\psi$. Blocks $X = \lfloor\sqrt Y\rfloor/2$, random $Y$ over a $20$ % window.

## 2. Independent implementation (protocol)

`mine.py` rebuilds the minimiser from the definition with a different internal structure (the
$k = 1..16$ candidates as a chunked 2-D array reduced by `argmin`, instead of a running `np.where`;
the integer part taken as $Y // x^2$ rather than by rounding) and its own run/passage segmentation.
Against `h213/core.minim` on a full block: **$\max|\Delta a| = 0$, zero $k$ differences, zero narrow
differences, zero indicator differences** at $Y = 10^8$ and $10^{10}$ — better than the $10^{-12}$ I
registered. At $10^{10}$ it reproduces h221's aggregates: $\sum|B_{\rm run}|/\mu = 0.09207$ against
$0.0924$ ($0.4$ %), $\sum|B_{\rm pass}|/\mu = 0.60217$ against $0.601$, $N_{\rm run} = 53.88$ against
$53.74$, and the fragment/bulk ratio $0.897$ against $0.895$ ($0.2$ %, registered tolerance $5$ %).

## 3. The crux: two populations, not one law (`crux.py`, `pops.py`)

The binned table at $10^{10}$ (and identically at the other scales) shows the structure at once:

| $\ell$ | $n$ | $E\lvert B\rvert$ | $E\sqrt{Q_{\rm in}}$ | $n_{\rm pass}$ | $\lvert B\rvert/\sqrt{Q_{\rm in}}$ | $\lvert B\rvert/\sqrt\ell$ | $\bar k$ |
|---|---|---|---|---|---|---|---|
| $3.9$ | $4242$ | $0.690$ | $0.690$ | $1.00$ | $1.000$ | $0.347$ | $28.3$ |
| $12.0$ | $7874$ | $1.214$ | $1.214$ | $1.00$ | $1.000$ | $0.359$ | $26.5$ |
| $22.0$ | $917$ | $1.249$ | $1.251$ | $1.02$ | $0.997$ | $0.267$ | $30.8$ |
| $388.4$ | $49$ | $1.700$ | $2.613$ | $14.53$ | $0.680$ | $0.088$ | $12.5$ |
| $1092.7$ | $136$ | $3.064$ | $4.417$ | $38.16$ | $0.685$ | $0.093$ | $10.8$ |
| $3749.4$ | $1059$ | $5.822$ | $8.431$ | $109.75$ | $0.686$ | $0.096$ | $11.7$ |
| $10424.9$ | $900$ | $9.787$ | $13.764$ | $216.83$ | $0.707$ | $0.097$ | $15.8$ |

Short runs have $n_{\rm pass} = 1.00$ **exactly** — the run *is* one passage, so $|B|/\sqrt{Q_{\rm in}} = 1$
and $|B|/A_{\rm in} = 1$ are tautologies, not measurements. Long runs have $14$–$217$ passages and a
*flat* $|B|/\sqrt{Q_{\rm in}} \approx 0.68$–$0.71$. Between $\ell \approx 30$ and $\ell \approx 400$ there
are too few runs to bin. Splitting on $n_{\rm pass} = 1$ (`pops.py`), the within-population exponents are

| $Y$ | $p_{\rm single}$ | $p_{\rm multi}$ | mass single | $\bar k$ single | $\bar k$ multi |
|---|---|---|---|---|---|
| $10^{7}$ | $0.602 \pm 0.031$ | $0.466 \pm 0.036$ | $0.295$ | $9.1$ | $4.8$ |
| $10^{8}$ | $0.601 \pm 0.025$ | $0.544 \pm 0.026$ | $0.330$ | $13.0$ | $6.5$ |
| $10^{9}$ | $0.542 \pm 0.014$ | $0.487 \pm 0.028$ | $0.413$ | $19.5$ | $9.7$ |
| $10^{10}$ | $0.545 \pm 0.009$ | $0.527 \pm 0.028$ | $0.472$ | $27.4$ | $13.4$ |
| $10^{11}$ | $0.510 \pm 0.010$ | $0.486 \pm 0.035$ | $0.532$ | $41.7$ | $20.4$ |
| $10^{12}$ (held out) | $0.485 \pm 0.009$ | $0.529 \pm 0.045$ | $0.590$ | $60.5$ | $29.0$ |

**$p = 1/2$ in both populations; $1/3$ is excluded by $17\sigma$ in the single population at $10^{12}$ and
by $4$–$6\sigma$ in the multi population.** The pooled fit returns $0.309$–$0.322$ (an independent
reproduction of 264's $p$), so the discrepancy is entirely the mixing of the two clouds.

**The population boundary is four coincident cuts.** The mass share with $\gamma\ell^2 < 1$ equals the
single-passage mass share to three digits at every scale: $0.473 = 0.473$ ($10^{10}$),
$0.532 = 0.532$ ($10^{11}$), $0.590 = 0.590$ ($10^{12}$); and 264's own "shorter than one cell" shares
$0.299, 0.332, 0.414, 0.473, 0.532$ reproduce my $0.295, 0.330, 0.413, 0.472, 0.532$. Measured periods
per passage: $\ell/\bar k = 0.35, 0.37, 0.36$ for fragments against $2.88, 2.99, 2.95$ for bulk passages.
So, for a run,
$$n_{\rm pass} = 1 \iff \ell < \gamma^{-1/2} \iff \gamma\ell^2 < 1 \iff \text{no complete period},$$
and the bulk figure $2.95$ is an independent reproduction of section 258's "$2.5$–$3.0$ periods".

## 4. The mechanism (computed, with one step heuristic)

*Fragments* hold $0.36$ of a period, so no Raabe collapse is available and the sawtooth values behave as
independent signs: $|B_{\rm run}| \approx c_f\sqrt\ell$ with $c_f \approx 0.33$ ($|B|/\sqrt\ell = 0.332,
0.312, 0.347, 0.359, 0.341$ in the small-$\ell$ bins). **Heuristic step:** the independence of the signs,
which the exponent $1/2$ and the sign-flip null together support but do not prove.

*Bulk runs* decompose exactly as the directive's chain, with the constants measured:
$|B_{\rm run}| = 0.67\text{–}0.70\sqrt{Q_{\rm in}}$ (flat in $\ell$), $Q_{\rm in} = n_{\rm pass}\cdot
E[B_{\rm pass}^2]$, $n_{\rm pass} \propto \ell^{0.785 \pm 0.01}$ ($0.786, 0.785, 0.769$ at $10^{10}$–$10^{12}$),
and $E[B_{\rm pass}^2] \propto \ell^{0.32}$ because within the bulk longer runs carry larger $k$
($\mathrm{d}\log\bar k/\mathrm{d}\log\ell = +0.134, +0.146, +0.154$, correlation $+0.49$ to $+0.70$) and
258's law makes $|B_{\rm pass}| \propto k/j_{\min}$. Composing: $\sqrt{Q_{\rm in}} \propto \ell^{0.55}$ and
$|B_{\rm run}| \propto \ell^{0.53}$, against the measured $p_{\rm multi} = 0.529 \pm 0.045$ and
$p(\sqrt{Q_{\rm in}}) = 0.552$ at $10^{12}$. Each passage carries $O(1)$ mass
(rms $B_{\rm pass} = 16.67/\sqrt{281} = 0.995$ at $10^{11}$), as 258 requires.

**My registered mechanism P6 is refuted as stated and holds inside the bulk.** I predicted
$\mathrm{d}\log k/\mathrm{d}\log\ell = 1/3$ with correlation $\ge 0.5$ *pooled*; pooled it is
$-0.092$ to $-0.118$ with correlation $-0.70$ to $-0.78$ (the sign reversed, because fragments pair
large $k$ with small $\ell$), and inside the bulk it is $+0.14$, not $1/3$. The directive's Fresnel
candidate (P7) is confirmed negative where it matters: $\gamma\ell^2 < 1$ on exactly the fragment
population, which carries $0.59$ of the mass at $10^{12}$, so stationary phase in the run variable
cannot be the source of the exponent; its clause "mass-weighted median $\gamma\ell^2 \le 1$" holds only
at $10^{11}$–$10^{12}$, where fragments carry the majority, and fails at $10^7$–$10^{10}$ — the median
crosses with the populations, which is also why `crux.py` printed $131, 287, 559, 506, 0.009$.

## 5. Why $0.0933$ is flat: a crossover of two laws of different kind (`split.py`, `laws.py`)

Splitting $\sum|B_{\rm run}|/\mu$ into its fragment and bulk halves:

| $Y$ | $K_0$ | frag | bulk | total | frag/bulk |
|---|---|---|---|---|---|
| $10^{7}$ | $8.41$ | $0.03093$ | $0.07393$ | $0.10486$ | $0.418$ |
| $10^{8}$ | $12.33$ | $0.03177$ | $0.06424$ | $0.09602$ | $0.495$ |
| $10^{9}$ | $18.10$ | $0.03787$ | $0.05375$ | $0.09161$ | $0.704$ |
| $10^{10}$ | $26.57$ | $0.04339$ | $0.04847$ | $0.09186$ | $0.895$ |
| $10^{11}$ | $38.99$ | $0.04923$ | $0.04334$ | $0.09258$ | $1.136$ |
| $10^{12}$ | $57.24$ | $0.05615$ | $0.03898$ | $0.09513$ | $1.440$ |

Fitted exponents in $Y$ (jackknife spread over the scales): total $-0.0097 \pm 0.0094$, fragment
$+0.0566 \pm 0.0088$, bulk $-0.0578 \pm 0.0045$. **The flat $0.0933$ of sections 263 and 264 is a
crossover, not a cancellation of a power against a logarithm**, and the two terms cross at $Y \approx
3\cdot10^{10}$. Against candidate laws, by residual spread over the six scales:

| term | best | second | third | constant |
|---|---|---|---|---|
| frag | $Y^{+0.0550}$, $2.91$ % | $K_0^{0.3}$, $3.45$ % | $\ln K_0$, $4.47$ % | $21.91$ % |
| bulk | $1/\ln K_0$, $\mathbf{1.11}$ % | $Y^{-0.0556}$, $2.21$ % | $K_0^{-0.3}$, $3.19$ % | $22.41$ % |
| total | $Y^{-0.0074}$, $3.65$ % | constant, $4.78$ % | $K_0^{-0.3}$, $17.77$ % | $4.78$ % |

So the question "$\ln K_0$ or $K_0^{0.3}$" splits: the **bulk** term is a logarithm, $0.158/\ln K_0$,
fitting at $1.11$ % and beating the free power with one parameter fewer; the **fragment** term is a
genuine power, $\ln K_0$ being the worst of the three rising laws. Section 264's single ambiguity was
an artefact of adding two terms that obey different laws. (My registered P8/P10 predicted the
ambiguity would survive; it survives for the fragment term, where the power and $K_0^{0.3}$ are
$0.5$ % apart, and is resolved for the bulk term.)

## 6. Consequence for 48 (item 4), and it is robust

$\sum|B_{\rm run}|/\mu$ has already turned upward: $0.09161$ at $10^9$, $0.09186$, $0.09258$, $0.09513$ at
$10^{12}$. The fragment term dominates from $Y \approx 3\cdot10^{10}$ and rises on **every** candidate law
for it ($Y^{+0.055}$, $K_0^{0.3}$, or even $\ln K_0$). Hence

> $\sum|B_{\rm run}|$ is **not** $o(\mu)$: the run decomposition supplies no asymptotic saving, and its
> bound degrades like $Y^{+0.055}$ relative to $\mu$.

This conclusion does not depend on resolving the log-versus-power ambiguity, which is why it can be
stated now — and it was registered before the $10^{12}$ run. Section 263's "the honest target for 48 is
again $\omega(1)$" must therefore be read as a statement about the measured range, not an asymptotic one;
the passage bound $0.19\ln K_0$ and the run bound $0.0933\,Y^{o(1)}$ are both $\Omega(\mu)$ asymptotically,
the run bound overtaking the passage bound only near $Y \approx 10^{40}$–$10^{50}$.

**What 48 needs from here.** The mass is migrating to the fragments: $0.59$ at $10^{12}$ and rising like
$Y^{0.055}$, carried by $N_{\rm frag} \propto Y^{0.277}$ runs of mean length $\propto Y^{0.19}$, each a
sawtooth sum over less than one period with no internal cancellation to find (the random walk is the
truth there, not a slack bound). So the elementary side of 48 is now exactly: **cancellation between the
$\asymp Y^{0.28}$ fragment sums**, each of size $O(\sqrt{\ell_{\rm frag}}) = O(Y^{0.095})$. Section 264's
$R_{\rm run} = 1.10 \pm 0.03$ says that between-run cancellation is at the random-sign null, so this is
the same wall as sections 248 and 259 one level down — but it is now attached to a population that is
structurally simple (single passage, no complete period, $\ell/k = 0.36$), which the bulk never was.

## 7. Registered scoring

**PREDICTION.txt.** P1 **fails**: the pooled slope of $\log|B_{\rm run}|$ on $\log\sqrt{Q_{\rm in}}$ is
$0.82$–$0.91$, not $1.00 \pm 0.08$ — but the failure is the two-population artefact, and *within* the
multi population the ratio is flat at $0.68$–$0.71$ as P1's flatness clause demanded. P2 **fails**:
$\sqrt{Q_{\rm in}} \propto \ell^{0.41\text{–}0.46}$ pooled and $\ell^{0.55}$ in the bulk, never $\ell^{1/3}$.
P3 holds in branch (A) for the count ($n_{\rm pass} \propto \ell^{0.70}$ pooled, $0.785$ in the bulk) but
its "per-passage mass flat" clause **fails** ($\propto \ell^{+0.13}$ pooled, $\ell^{+0.32}$ in the bulk).
P4 **fails** ($|B|/\sqrt\ell$ is flat within each population, not falling like $\ell^{-1/6}$). P5 holds in
substance. **P6 refuted** (sign reversed pooled; $+0.14$, not $1/3$, in the bulk). P7 holds where the
fragments dominate. P8 holds for the fragment term, **fails** for the bulk term, which $1/\ln K_0$ fits at
$1.11$ %. P9 holds. P10's consequence holds, its mechanism does not: the flatness is a crossover of two
different laws, not a power cancelling a logarithm. P11 holds — **score stays 47**.

**PREDICTION2.txt (held out at $10^{12}$, registered first).** Q1 holds ($0.09513 \in [0.090, 0.098]$).
Q2 holds (frag $0.05615$ against $0.0560 \pm 0.0025$; bulk $0.03898$ against $0.0379 \pm 0.0025$).
**Q3 holds to three digits** ($1.440$ against $1.44 \pm 0.15$) — the clause that distinguishes a crossover
of two powers from one flat law. Q4 holds ($0.485 \pm 0.009$, $0.529 \pm 0.045$; $1/3$ excluded at
$17\sigma$). Q5 holds but for its $N_{\rm bulk}$ clause, which **fails** ($14.9$ against $11.9 \pm 2.5$);
$N_{\rm frag} = 171.3$ against $163 \pm 25$ and $\ell_{\rm frag} = 22.4$ against $23.2 \pm 4$ hold.
Q6 holds ($0.590$ against $0.59 \pm 0.03$). The implementation clause holds exactly (zero differences).

## 8. What is owed

The independence of the fragment signs (§4) is heuristic, supported by the exponent and the sign-flip
null; a proof would need the joint distribution of $(\alpha_x - a_x)$ along a sub-period stretch. The
fragment count law $N_{\rm frag} \propto Y^{0.277}$ and length law $\ell_{\rm frag} \propto Y^{0.19}$ are
fitted, not derived, and together they carry the whole asymptotic statement of §6, so they are the next
thing to derive. The bulk law $0.158/\ln K_0$ is fitted at $1.11$ % over six scales and should be
derivable from $n_{\rm pass} \propto \ell^{0.785}$ plus 258's per-passage law.
