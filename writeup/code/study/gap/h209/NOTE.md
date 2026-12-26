# h209 — Ideas 5 and 16 in the weight-free form: the rewriting is an identity, the algebraic $\Psi$ is not valid, and the saving that is needed is $\omega(1)$

Registered 13:57:51 UTC, 26 Dec 2026 (`PREDICTION.txt`, `REGISTERED.sha256`); runs 13:59–14:35 UTC.
Scripts, all written here from the definition of the narrow sum and not reused from h207:
`rewrite.py` (labels, passages, the identity, the $\ell^1$ masses, the $j$-derivatives),
`windowT.py` (the realised sums at every $Y$ of a window), `windowS.py` (the same on a strided,
decorrelated sample). Data: `r5000.json`, `r3600.json`, `r1e10.json`, `w5000.json`, `w1e9.json`,
`w1e10.json`, `s1e10.json`.

Inputs taken as given: Theorem N and Proposition 4.2 (as corrected by h202) of
`../../notes/THEOREM_N_26DEC.md`; sections 247, 248, 249, 250 of `../../notes/GAP_25DEC.md`.
Labels, minimiser and the cut $k > k_1 = 0.44\gamma^{-1/6}$ exactly as in `../h205/window.py`.

## 1. (P1) The weight-free form is an exact identity — with the *true* midpoint

**Lemma 5 (proved; verified to $10^{-11}$).** Let $\theta = (k,n,j)$ be a narrow passage whose $x$ form an
interval $I$ of consecutive integers, $L = n + j/k$, $c_0 = 2\sqrt{YL} = \nu u$, $u = \sqrt Y$,
$x_{\rm mid} = \tfrac12(\min I + \max I)$, $G_m = \sum_{x\in I}e(-mjx/k)$ and
$D_m = \sin(\pi mj|I|/k)/\sin(\pi mj/k)$. Then

$$e(mc_0)\,G_m \;=\; \operatorname{sgn}(D_m)\,\bigl|G_m\bigr|\;e\bigl(m\,u\,\Psi_x(\theta)\bigr),
\qquad \boxed{\ \Psi_x \;=\; 2\sqrt L \;-\; \frac{j\,x_{\rm mid}}{k\,u}\ }$$

*Proof.* A geometric sum over an interval of consecutive integers factors as
$G_m = e(-mj\,x_{\rm mid}/k)\cdot D_m$ with $D_m$ real, so $\arg(e(mc_0)G_m) = 2\pi m(c_0 - jx_{\rm mid}/k)$
up to the sign of $D_m$; and $m c_0 - mjx_{\rm mid}/k = mu\bigl(2\sqrt L - jx_{\rm mid}/(ku)\bigr)$. $\square$

**Verified** (`rewrite.py`, $m = 1,2,3$, all narrow passages): every passage is an interval
(interval share $1.000$ at $(Y,X) = (10^8,5000), (10^8,3600), (10^{10},41\,975)$ — h179's non-interval
passages do not occur at these $\eta$), the identity holds to a median phase error of
$3.6\cdot10^{-12}$, $4.0\cdot10^{-12}$, $4.7\cdot10^{-11}$ on $98.7$ %, $98.1$ %, $98.4$ % of the
$(\theta,m)$ pairs, and the remaining $1.3$–$1.9$ % sit at exactly $0.5$ — the pairs with $|G_m| < 10^{-9}$,
where $\operatorname{sgn}(D_m)$ is the sign of a vanishing kernel and carries no information. In the
aggregate the identity is exact: $\sum_\theta\operatorname{sgn}(D_1)|G_1|e(u\Psi_x)$ reproduces
$T_{\rm true} = \sum_\theta e(c_0)G_1$ to every digit (relative error $0.0$, all three runs;
$T = 6.400 + 2.910i$, $13.358$ in modulus, $17.803$ in modulus).

So **section 250's rewriting is correct as an identity.** It is, however, pure bookkeeping: it moves the
midpoint phase out of the weight and into the frequency. No arithmetic is created.

## 2. (P2) The *algebraic* $\Psi$ of section 250 is not a valid substitute

Section 250 states the target with $\Psi = (n+L)/\sqrt L = 2\sqrt L - (j/k)/\sqrt L$, i.e. with
$x_{\rm mid}$ replaced by $x_{\ast} = u/\sqrt L$. The substitution costs the phase
$\delta_\theta = j(x_{\rm mid} - x_{\ast})/k$ **cycles**, and $x_{\rm mid} - x_{\ast} = O(1)$ in $x$ means
$\delta = O(1)$ in cycles, i.e. no control mod $1$ at all. Measured:

| $(Y, X)$ | median $|\delta|$ | mean $|\delta|$ | max $|\delta|$ | $\bigl|\sum\pm|G_1|e(u\Psi)\bigr|$ | $|T_{\rm true}|$ |
|---|---|---|---|---|---|
| $10^8$, $5000$ | $0.120$ | $1.123$ | $26.2$ | $21.57$ | $7.03$ |
| $10^8$, $3600$ | $0.088$ | $0.576$ | $18.6$ | $11.51$ | $13.36$ |
| $10^{10}$, $41\,975$ | $0.214$ | $2.327$ | $106.8$ | $83.02$ | $17.80$ |

The algebraic form overstates the first harmonic by factors $3.1$ and $4.7$ at $\eta = 0.129$ and
understates it by $1.2$ at $\eta = 0.111$; the discrepancy is $4.6$–$10.1$ % of the $\ell^1$ mass, which is
the whole size of the object. **Correction to section 250:** "Theorem N = non-concentration of
$u\Psi \bmod 1$ with $\Psi = (n+L)/\sqrt L$" is *not* an equivalent restatement. The exact statement is
non-concentration of $u\Psi_x = c_0 - jx_{\rm mid}/k$, whose second term is an integer datum of the
passage (where the crossing sits inside its interval), not an algebraic function of $(k,n,j)$. The
median error $0.12$–$0.21$ cycles is h207's "median $3.2$ % of the half-length" seen in the phase, where
a $3$ % positional error is a $12$ % phase error; the mean and the maximum are what matter for a sum.

*What survives.* The phase splits as an irrational part and a rational one,
$$u\,\Psi_x \;=\; \underbrace{2\sqrt{YL}}_{\text{square-root phase}} \;-\; \underbrace{\frac{j\,x_{\rm mid}}{k}}_{\text{a } 2k\text{-th root of unity}},$$
since $2x_{\rm mid} \in \mathbb Z$. That is idea 5's "Farey exponential sum" in its correct form: the
rational part is a root of unity of denominator $k \le K_0$, and it is *not* removable, because
$x_{\rm mid}$ depends on $j$.

## 3. (P3) The $\ell^1$ masses, and the saving that is actually needed

Per $Y$ (`rewrite.py`), and as means over a window (`windowT.py`, `windowS.py`), against $Y^{1/3}$ and
against the block's own vertex count $\mu_{\rm block} = \#\{x : \alpha_x \ge a_x\}$:

| | $10^8$, $X{=}5000$ | $10^9$, $X{=}10\,783$ | $10^{10}$, $X{=}41\,975$ |
|---|---|---|---|
| sample | $3000$ consecutive $Y$ | $1200$ consecutive | $300$, stride $1009$ |
| $\mu_{\rm block}/Y^{1/3}$ | $0.4812$ | $0.4696$ | $0.4893$ |
| passages $P/Y^{1/3}$ | $0.3952$ | $0.3820$ | $0.3604$ |
| $\sum_\theta|B_\theta|/Y^{1/3}$ | $0.2031$ | $0.2034$ | $0.2217$ |
| $\sum_\theta|B_\theta|/\mu_{\rm block}$ | $0.4220$ | $0.4332$ | $0.4532$ |
| $\sum_\theta|G_1|/Y^{1/3}$ | $0.4253$ | $0.4295$ | $0.4755$ |
| $\sum_\theta\sum_{0<|m|\le M}|G_m|/(2\pi|m|)$, over $Y^{1/3}$ | $0.2318$ | — | $0.1975$ |

**The $\ell^1$ mass is of order $Y^{1/3}$, not $o(Y^{1/3})$: the theorem is not free.** $\sum|G_1| = c\,Y^{1/3}$
with $c = 0.425, 0.430, 0.476$ over three decades (ratio $1.12$ from $10^8$ to $10^{10}$, consistent with
the single logarithm $\ln K_0$ — $3.21$ to $3.80$, ratio $1.18$ — but a constant to the accuracy
available).

**But the saving needed is $\omega(1)$, not a power.** Per passage $|B_\theta| \approx 0.5$ on average
($0.203/0.395$, $0.203/0.382$, $0.222/0.360$): a passage is close to a full period of the rotation $j/k$,
so its sum is $O(1)$ however long it is, and the passage-level trivial bound is
$\sum|B_\theta| = (0.42$–$0.46)\,\mu_{\rm block}$ at $\eta \approx 0.12$ (and $0.62$–$0.64$ at the very top
of the band, THEOREM_N §4.2). Theorem N asks for $C_{\rm nar} = o(\mu)$. So the gap between what is
provable and what is wanted is **a factor $\omega(1)$ — any unbounded saving closes 48 on the top third**;
it is not a power, and in particular not square-root cancellation. This is the sharpest form of idea 4's
remark that "the saving needed is only a constant factor at the top".

## 4. (P5) What the truth does: a square-root law in the number of passages

| | $10^8$ (3000 consec.) | $10^9$ (1200 consec.) | $10^{10}$ (300, stride 1009) |
|---|---|---|---|
| $\mathrm{rms}\,C_{\rm nar}$ | $11.63$ | $22.76$ | $28.94$ |
| $\sqrt P$ | $13.54$ | $19.54$ | $27.87$ |
| ratio | $0.859$ | $1.165$ | $1.038$ |
| $\max|C_{\rm nar}|/\mu$ | $0.1230$ | $0.0881$ | $0.0896$ |
| $\max|C_{\rm nar}|/\sum|B_\theta|$ | $0.2821$ | $0.1973$ | $0.1884$ |
| $\max|T_1|/\sum|G_1|$ | $0.0435$ | $0.0315$ | $0.0210$ |

$\mathrm{rms}\,C_{\rm nar} = \sqrt P$ to within $16$ %: the realised narrow sum is a random walk over the
passages, each step $O(1)$. Hence the realised size is $\asymp\sqrt P \asymp 0.6\,Y^{1/6}$ against
$\mu \asymp 0.49\,Y^{1/3}$, i.e. the truth sits a factor $\asymp Y^{1/6} = K_0$ **below the trivial bound**
— the same $K_0$ that sections 234, 248 and 250 price in the other coordinates. P5's registered clauses
hold ($\max|T_1|/\sum|G_1| = 0.021$–$0.044 \le 0.35$; $\max|T_1|/Y^{1/3} = 0.008$–$0.019 \le 0.5$);
the sign balance of $\operatorname{sgn}(D_1)$ is $101{:}83$, $105{:}73$, $376{:}397$, i.e.
$+1.33\sigma$, $+2.40\sigma$, $-0.76\sigma$ in units $\sqrt{\#}$ — the registered "within $2\sqrt\#$"
fails once, marginally, and the signs are random-like, cancelling at order $\sqrt\#$.

*Window-length caveat (the lesson of 247).* The $10^9$ and $10^{10}$ runs over consecutive $Y$
($1200$ and $400$) are shorter than one correlation length ($P = 382$ and $773$), and their statistics are
unreliable: the consecutive $10^{10}$ run gave $\mathrm{rms} = 11.40$ against $28.94$ on the strided
sample, a factor $2.5$. Only the strided sample is quoted above.

## 5. (P4) No van der Corput in $j$, per $k$ — the wall is reproduced

With $\Psi$ (or $\Psi_x$; the difference is $O(1/u)$ in the derivative) one has, exactly,
$$\partial_j\Psi = \frac{j}{2k^2L^{3/2}},\qquad
\partial_j^2\Psi = \frac{1}{2k^2L^{3/2}} - \frac{3j}{4k^3L^{5/2}} .$$
Measured medians of $u|\partial_j\Psi|$ and $u|\partial_j^2\Psi|$: $80.8$ and $11.5$ ($10^8$, $X{=}5000$),
$41.5$ and $9.8$ ($X{=}3600$), $266.0$ and $23.9$ ($10^{10}$), against $Y^{1/6} = 21.5, 21.5, 46.4$:
both are $\asymp Y^{1/6}$, as Section 4.4 of the manuscript says. The second-derivative test over a
$j$-sum of length $k$ gives $k\sqrt{f''} + 1/\sqrt{f''}$, which exceeds the length $k$ for **$100$ %** of
the narrow passages (median ratio $3.4$, $3.2$, $4.9$). So the per-$k$ $j$-sum has no van der Corput
saving, the $k$-sum carries the $K_0$ of section 234 unchanged, and the weight-free rewriting does not
move either.

## 6. (P6) Positivity at the harmonic one asks about is tautological

For $w_\theta \ge 0$ and phases $\phi_\theta$, with $\phi_0$ the argument of $\sum w_\theta e(\phi_\theta)$,
$$\sum_\theta w_\theta - \Bigl|\sum_\theta w_\theta e(\phi_\theta)\Bigr|
= \sum_\theta w_\theta\bigl(1 - \cos 2\pi(\phi_\theta - \phi_0)\bigr)
= 2\sum_\theta w_\theta\sin^2\bigl(\pi(\phi_\theta - \phi_0)\bigr),$$
an **identity**: the deficit *is* the concentration, so "the weights are non-negative" does not bound the
sum it is asked about. Non-negativity is a hypothesis of majorant arguments (Fejér, Erdős–Turán,
Beurling–Selberg) that transfer information *between* harmonics. *Correction to my own first reading:*
those harmonics are **not** the sawtooth's own dilates $m\nu$ (which carry the $m$-th weights $|G_m|$);
Erdős–Turán keeps the weights fixed at $w = |G_1|$ and dilates only the phase, so the objects it needs
are new ones, $\sum_\theta|G_1|e(ru\Psi_x)$, measured in §9. Concretely, Erdős–Turán with
non-negative weights gives
$$\Bigl|\sum_\theta w_\theta e(\phi_\theta)\Bigr| \;\ll\; \frac{\sum w}{R} + \sum_{r=2}^{R}\frac1r\Bigl|\sum_\theta w_\theta e(r\phi_\theta)\Bigr|,$$
so an $\omega(1)$ saving follows from *any* $R \to \infty$ together with a $1/R$-saving at each harmonic
$r \le R$ — which, by §3, is exactly what 48 needs and no more. **That is the one place where the
$\omega(1)$ accounting and positivity meet**, and it is the form in which the problem should now be posed:
not square-root cancellation at one harmonic, but a $1/\log\log Y$-type saving at $\log\log Y$ harmonics.

## 8. The twist, measured (the input to Lemma 5 nobody had looked at)

`twist.py`, $400$ values of $Y$ at $10^8$ strided by $1009$ (decorrelated), $73\,150$ narrow passages in
all. Write $t_\theta = (j\,x_{\rm mid}/k) \bmod 1$ for the rational part of the phase and
$c_0 \bmod 1$ for the square-root part. Weyl sums in units of $\sqrt P$:

| $r$ | 1 | 2 | 3 | 4 |
|---|---|---|---|---|
| $\bigl|\sum e(rt_\theta)\bigr|/\sqrt P$ | $0.866$ | $1.330$ | $\mathbf{6.959}$ | $\mathbf{9.486}$ |
| $\bigl|\sum e(rc_0)\bigr|/\sqrt P$ | $0.297$ | $0.016$ | $0.053$ | $0.071$ |
| $\bigl|\sum e(r(c_0 - t))\bigr|/\sqrt P$ | $0.066$ | $0.149$ | $0.080$ | $0.206$ |

Three findings. (i) The twist alone has **small-denominator resonances at $r = 3$ and $r = 4$**
($7$–$9.5\sqrt P$, i.e. $2.6$ % and $3.5$ % of $P$): $2x_{\rm mid}$ is an integer and the small $k$
contribute coherently. (ii) The resonance does **not** survive the combination with the square-root
phase: the exact phase $u\Psi_x = c_0 - t$ is equidistributed at the $\sqrt P$ scale at every harmonic
tested. (iii) At **fixed** $k$ the twist is random-like — $|\sum_\theta e(t)|/\sqrt{n_k} = 0.32$–$2.08$
over the $14$ values of $k$ with $n_k \ge 30$ (median $1.296$), so the global resonance is an artefact of
aggregating over $k$, and there is no per-$k$ structure to exploit. The twist is uncorrelated with the
Farey fraction: $\mathrm{corr}(t, j/k) = -0.009$, $\mathrm{corr}(x_{\rm mid} - x_{\ast}, j/k) = -0.014$.
Midpoint deviations: median $0.29$, mean $2.36$, $71.3$ % below $0.5$ and $87.6$ % below $1$ — a thin but
genuinely heavy tail, which is why the mean phase error of §2 is $O(1)$ cycles.

**So assumption (b) is answered, negatively for both hopes.** There is no exploitable correlation (idea 5's
Ramanujan-sum hope needs the twist to depend on $j$ in a controlled way: it does not), and no per-$k$
conspiracy to blame for the wall either.

## 9. The Erdős–Turán harmonics, measured

`et.py`, same sample, $R_r = \bigl|\sum_\theta|G_1|e(ru\Psi_x)\bigr|\big/\sum_\theta|G_1|$:

| $r$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| mean | $0.0767$ | $0.0694$ | $0.1072$ | $0.0925$ | $0.0706$ | $0.0754$ | $0.0916$ | $0.0741$ |
| max over the sample | $0.2216$ | $0.1617$ | $0.2717$ | $0.2109$ | $0.1890$ | $0.1871$ | $0.2087$ | $0.2087$ |

Every harmonic sits at the square-root level $P^{-1/2} = 0.074$, **uniformly in $r$ up to $8$**, with no
growth: the truth satisfies the Erdős–Turán input with a factor $\sqrt P/R$ to spare. So the reduction of
§6 is not vacuous — what it asks for ($R_r \le 1/R$ for $r \le R$, some $R \to \infty$) is, empirically,
enormously true, and 48 is the problem of proving *any* of it.

## 7. Verdict

**Ideas 5 and 16 in the weight-free form: blocked, with one correction and one sharpening.**

1. Idea 5 has no content beyond section 250: the phase is exactly linear in $u$, so there is nothing to
   linearise, and the exact weight-free form (Lemma 5, proved and verified to $10^{-11}$) is bookkeeping,
   not arithmetic.
2. **Correction.** Section 250's algebraic $\Psi = (n+L)/\sqrt L$ is not a valid substitute for the true
   frequency: the midpoint phase is $O(1)$ *cycles* (mean $0.58$–$2.33$, max $19$–$107$), and replacing it
   changes the first harmonic by factors up to $4.7$. The invariant is
   $u\Psi_x = 2\sqrt{YL} - jx_{\rm mid}/k$, part square-root phase, part $2k$-th root of unity.
3. **Sharpening.** The $\ell^1$ mass is $(0.43$–$0.48)\,Y^{1/3}$ (not $o(Y^{1/3})$, so nothing is free),
   but the passage-level trivial bound is $(0.42$–$0.46)\,\mu$, so **the saving 48 needs is $\omega(1)$**,
   and by Erdős–Turán with the non-negative weights it suffices to save $1/R$ at each of $R \to \infty$
   harmonics, however slowly $R$ grows. The truth sits $\sqrt P \asymp K_0$ below the bound
   ($\mathrm{rms}\,C_{\rm nar}/\sqrt P = 0.86, 1.17, 1.04$ over three decades).
4. No method appears: per $k$ there is no van der Corput saving in $j$ ($100$ % of passages), and
   positivity at the first harmonic is an identity.

**Obstruction, with its assumptions.** *Every harmonic of the narrow sum is a sum of square-root phases
$2\sqrt{YL}$ at Farey-sampled $L$, twisted by roots of unity $e(-jx_{\rm mid}/k)$, at a single $u$* — the
Voronoi $n$-side at one $Y$ (THEOREM_N §4.4 and its prior-art note: no non-trivial bound is known for
$\sum_{N\sim M}w(N)e(\alpha\sqrt N)$ with $\alpha \gg M^{3/2}$ at a single $\alpha$). Its assumptions, in
the order I would break them: (a) *one $u$ at a time* — but the $\omega(1)$ accounting means an average
over a set of $u$ of density $\to 0$ would do, which sections 247 and 249 priced only for intervals, not
for sparse or structured sets of $u$; (b) *the twist is uncontrolled* — $x_{\rm mid} \bmod k$ against $j$
at fixed $k$ is the one arithmetic datum never measured; if that twist were equidistributed in $j$ the
$j$-sum would be a Ramanujan-type sum with square-root cancellation (idea 5's original hope, now with the
correct variable), and if it is not, its correlation with $j$ is a structure to exploit; (c) *all
harmonics at once* — by §6 only $R \to \infty$ harmonics with a $1/R$ saving are needed, so a bound that
is trivial at $m = 1$ but non-trivial for $m \in [R, 2R]$ would also close 48.

(b) is now measured and closed (§8): the twist is uncorrelated with $j/k$ ($-0.009$), random-like at
fixed $k$ (median $1.30\sqrt{n_k}$), and its only structure — resonances at $r = 3, 4$ worth $7$–$9.5\sqrt P$
— dies against the square-root phase. So the live assumptions are (a) and (c), and of the two, (c) is now
the sharpest form of 48 I can state: **prove $R_r = o(1)$ uniformly for $r \le R$, any $R \to \infty$**
(§9 measures $R_r = P^{-1/2}$ uniformly to $r = 8$). Next step, cheap and decisive for (a): the same
$R_r$ on *sparse, structured* sets of $u$ (arithmetic progressions, smooth-number shifts), where sections
247 and 249 priced only intervals — the $\omega(1)$ accounting admits an average over a set of density
$\to 0$, and that is the one averaging the pointwise statement has never been allowed to use.
Score **47**.
