## 329. The pointwise/average audit of the 49/50 floors: **the case is not weaker — averaging is not the defect, a direction error in the derivation is, and the fluctuation that raised the alarm is a $\sqrt{\text{count}}$ effect decaying like $Y^{-1/8}$** (h285, registered $20{:}5x$ UTC, verdict hashed before the held-out $10^{12}$ run; [`../gap/h285/NOTE.md`](../gap/h285/NOTE.md), `audit.py`, `r1check.py`, three json)

Section 325 found Theorem SS part (ii) exact only in the mean over $Y$, and section 311 found the
realised $\min_M[M+|\mathrm{ND}(Y,M)|]$ dipping below ND3's $2\sqrt2\,Y^{1/4}$ at most individual
$Y$. Taken together those read as: *the floors are averages and the target is pointwise.* This
section audits all seven floors and finds the reading wrong in both halves.

**1. Lemma IO (what a barrier actually needs; proved, one line).** To refute "cost $\le$ polylog
at **every** $Y$" it suffices to exhibit the floor at **infinitely many** $Y$ — one $Y$ per scale.
*Proof.* A uniform upper bound is contradicted by a single violating instance per scale.
$\square$ Hence an average lower bound is **more** than enough: if
$\mathbb E_{Y\in[X,2X]}[\mathrm{cost}] \ge F(X)$ and $\mathrm{cost}(Y) \le C$ for every $Y$, then
$C \ge F(X)$. The project's rule ("exactly, at every $Y$") makes the thinness of the hard set
irrelevant: a method that is polylog on a density-$1$ set and slow on a thin set **already fails
the rule**, so no barrier needs the hard set to be large. *Averaging is not the defect.*

**2. Lemma CC (the defect that is real; proved, one line).** $\min_M$ is concave in the family, so
$$\mathbb E_Y\Bigl[\min_M\bigl(M+|\mathrm{ND}(Y,M)|\bigr)\Bigr]\;\le\;\min_M\bigl(M+\mathbb E_Y|\mathrm{ND}(Y,M)|\bigr).$$
ND3 (293.4) and the per-piece floor (288.3) both evaluate the balance **at the mean count**
($2\sqrt Y/M$, resp. $2\ell/M$). By CC that quantity bounds the mean cost from **above**, not from
below. So as derived neither is a lower bound in any mode — pointwise, almost-sure or average —
without a lower bound on the count that holds *simultaneously in $M$*. This is a defect of
derivation, not of quantifier, and it is the one thing the audit upholds.

**3. What repairs it, and it repairs both.** The pointwise statement that *is* available in the
model of 286 Prop 3 (per-execution charges, Proposition R of 311) is
$\mathrm{cost}(Y)\ \ge\ \min_M[M+|\mathrm{ND}(Y,M)|]$ at every $Y$, and the count's **relative
fluctuation decays**: $|\mathrm{ND}(Y,M^{\ast})|$ is a count of size
$2A/M^{\ast}=\sqrt2\,Y^{1/4}$, so a $\sqrt{\text{count}}$ law predicts relative spread
$2^{-1/4}Y^{-1/8}$. Measured $\mathrm{CV}(\rho_{\rm ND})$, $\rho_{\rm ND}=|\mathrm{ND}(Y,M^{\ast})|/(2A/M^{\ast})$:

| $Y$ | $n_Y$ | count | Poisson CV | measured CV | ratio |
|---|---|---|---|---|---|
| $10^{8}$ | 60 | 141.4 | 0.0841 | 0.1498 | 1.78 |
| $10^{10}$ | 60 | 447.2 | 0.0473 | 0.1297 | 2.74 |
| $10^{12}$ (held out) | 24 | 1414.2 | 0.0266 | **0.0627** | 2.36 |

Fitted $\mathrm d\log\mathrm{CV}/\mathrm d\log Y=-0.0946$ against the $\sqrt{\text{count}}$ value
$-1/8=-0.125$ (three points, $\mathrm{SE}(\mathrm{CV})\approx0.091\,\mathrm{CV}$ at $n=60$ and
$0.144\,\mathrm{CV}$ at $n=24$, so $\approx1.5\sigma$: the decay is confirmed, the exponent is
consistent with $-1/8$ and **not pinned**). The overdispersion factor $\approx2$–$2.7$ is flat and
is section 325's divisor clustering ($\mathrm{Var}/\mathrm{mean}^2=1.6$–$1.9$).

**So ND3 holds pointwise in the form $\bigl(1-O(Y^{-1/8})\bigr)\,2\sqrt2\,Y^{1/4}$** — the constant
is not a pointwise floor at finite $Y$, the exponent $1/4$ is untouched, and **section 311's
measured $Y^{-1/8}$ deficit and section 325's "averaged" diagnosis are the same phenomenon**: the
$\sqrt{\text{count}}$ fluctuation of a count of size $Y^{1/4}$. Nobody had connected them, and
neither is an anomaly.

**4. The violation is real at the scales we compute at, and bounded.** $c(Y)=\min_M[M+|\mathrm{ND}|]/(2\sqrt2 Y^{1/4})$:

| $Y$ | median | mean | min | max | fraction $<1$ |
|---|---|---|---|---|---|
| $10^{8}$ | 0.9794 | 0.9823 | 0.8479 | 1.1665 | $0.667$ |
| $10^{10}$ | 1.0078 | 1.0135 | 0.8998 | 1.3435 | $0.433$ |
| $10^{12}$ (held out) | 0.9933 | 0.9978 | 0.9377 | 1.0798 | $0.625$ |

Worst case $15$ % below the stated constant; $\rho_{\rm ND}$ over $150$ random $Y$ at $10^{8}$ has
min $0.6486$, median $1.0110$, CV $0.1618$. **Proposition R1 re-verified in exact integers at three
further $(Y,M)$ — $0$ mismatches** ($27{=}27$, $130{=}130$, $13{=}13$), on top of the six the main
session checked.

**5. The audit.** (A) pointwise at every $Y$; (B) average over $Y$; (C) pointwise up to a constant factor.

| # | floor | class | expectation over | does its use need pointwise? |
|---|---|---|---|---|
| 1 | ND3 $2\sqrt2Y^{1/4}$ (293.4) | **(C)** | uniform $Y$ in a dyadic range | yes, and it has it as $(1-O(Y^{-1/8}))$ — the *constant* does not |
| 2 | per-piece $\Theta(\sqrt\ell)$ (288.3) | **(C)**, says so | pieces at one $Y$ ("on average, range $0.84$–$1.24$") | exponent yes, constant no |
| 3 | output floor $\ge1/2$ (286 Prop 3) | **(C)** via Prop 2's *expected* mismatch fraction $1/(d+2)$ | $t$ within one piece | yes; holds up to the $\pm24$ % of item 6 — and section 327, which landed while this ran, shows the mismatch *correction* is pointwise one integer (Prop BR2), so the floor is enumeration-only for both $\Theta(\ell/M)$ terms: the averaged quantity is the **count**, not the summary |
| 4 | SS (i) tapered identity | **(A)** proved | — | yes; **but it is 293's ND2 restated** |
| 5 | SS (ii) densities, $1+\ln(M/2)$ | **(B)**, $\mathbb E$ written but unexplained | uniform $Y$ | lower bound needed; R1 shows it **is** the obstruction |
| 6 | SS (iii) duality $MH=\sqrt Y$ | **(A)** definitional given $H=A/M$ | — | yes |
| 7 | SS (iv) crossover $Y^{1/4}/\sqrt2$ | **(A)** pointwise (325: median $1.007$–$1.068$) | — | yes |
| 8 | SS (v) Poisson gaps | **refuted** at $10^{13}$ (325) | — | affects part (v) only |
| 9 | ladder row $(d+3)/(2(2d+3))$ (276, 285) | **(C)** — deterministic algebra on Prop 2's averaged input | $t$ within a piece | exponent yes |
| 10 | Theorem S (302) | **(A)** unconditional, "for every $x\in[X,2X]$" | — | yes |
| 11 | Proposition R (311) | **(A)** per-execution, every coin string | — | yes |
| 12 | Theorem N / point 48 (216–217, 284) | **(A)** as *stated* ("at every $Y$"); evidence is typical-$Y$ | sampled $Y$ | — see item 6 below |

**6. Two reversals of my own framing, both measured.** (a) The per-piece count fluctuates **more**
than the global one: $\mathrm{CV}(\rho_{\rm pc})=0.2441$ over 40 pieces against $0.1498$ for
$\rho_{\rm ND}$ at the same scale (min $0.444$, max $1.586$). The reason is elementary and I had it
backwards: a piece averages over $\ell$ points, $\mathrm{ND}$ over $A=\sqrt Y\gg\ell$. **So the
per-piece floor of 288.3 is the *less* concentrated of the two, not the more.** (b) The mean of
$c(Y)$ is not forced below $1$: at $10^{10}$ it is $1.0135$, because $\mathbb E|\mathrm{ND}|$
exceeds $2A/M$ ($\rho_{\rm ND}$ mean $1.039$) by the $O(\ln M)$ term, so the stated constant sits
*below* $\min_M[M+\mathbb E|\mathrm{ND}|]$ and Lemma CC does not pin it to $1$.

**7. Point 48 is the one with the opposite mismatch, and it is mild.** Theorem N is stated at every
$Y$; its support (324: $|{\rm net}|/\Sigma|B|$ median $0.0353$, net $\asymp Y^{0.19}$) is a fit over
sampled $Y$. Measurement cannot establish an every-$Y$ claim, so the gap is unclosable by
measurement — but within 324's own 24 samples even the **worst** $Y$ has $R=0.1401$, giving
${\rm net}\le0.14\cdot0.30\,Y^{1/3}=0.042\,Y^{1/3}<\mu$, so no sampled $Y$ comes near failing. The
honest label is **claim (A), evidence (B)**, with the sup over $Y$ untested.

**8. Amendments owed** (sections not edited here).

- **293 item 4.** Quoted: *"$\mathrm{cost}\ \ge\ \min_M[M+2\sqrt Y/M] = 2\sqrt2\,Y^{1/4}$"*.
  Replace by: *"$\mathrm{cost}(Y)\ \ge\ \min_M[M+|\mathrm{ND}(Y,M)|]$ at every $Y$ (per-execution,
  Proposition R); since $|\mathrm{ND}(Y,M)| = (2\sqrt Y/M)(1+O(Y^{-1/8}))$ with the exponent
  measured at $-0.095$ over four decades, this is $(1-o(1))\,2\sqrt2\,Y^{1/4}$ pointwise. The
  constant itself is **not** a pointwise floor: $c(Y)<1$ at $0.667$, $0.433$, $0.625$ of random $Y$
  at $10^{8},10^{10},10^{12}$, worst case $0.848$."*
- **288 item 3.** After *"on average (range 0.84–1.24)"* add: *"and the per-piece count is the less
  concentrated of the project's two counts, $\mathrm{CV}=0.244$ against $0.150$ for
  $|\mathrm{ND}|$ (329), because a piece averages over $\ell$ points and $\mathrm{ND}$ over
  $\sqrt Y$."*
- **314 part (ii).** Quoted: *"$\frac{\mathbb E|\mathrm{Shell}(Y,A/M)|}{\mathbb E|\mathrm{ND}(Y,M)|}=1+\ln\frac M2$ **exactly**"*.
  Replace by the same display with: *"the expectation being over $Y$ uniform in a dyadic range (325,
  329). The pointwise ratio is not this constant, and by Proposition R1 a pointwise **lower** bound
  on $|\mathrm{ND}(Y,M)|$ is a statement about the divisor counts of the integers within $A/M$ of
  $Y$ — the theorem's own object — so only the upper bound $\ll (A/M)Y^{o(1)}$ is unconditional."*
- **314 part (i).** Add: *"This is Theorem ND2 of section 293 item 3 restated; the size laws of part
  (ii), including $1+\ln(M/2)$, are also 293's. What is new here is the explicit density argument,
  $H^{\ast}=Y^{1/4}/\sqrt2$, and the forbids/permits analysis."*

Section 327 (concurrent) is consistent with this audit and sharpens item 3: its Proposition BR2 makes the mismatch correction one integer at both cuts, so what remains averaged in the output floor is the count of corrections, never the repair itself.

**9. For the barrier paper.** *Which floors are pointwise.* Theorem S, Proposition R and Theorem SS
parts (i), (iii), (iv) hold at every $Y$ unconditionally. ND3, the per-piece $\Theta(\sqrt\ell)$ and
Theorem SS part (ii) are stated at the mean count over $Y$; by concavity of $\min_M$ that value
bounds the *mean* cost from above rather than below, so as derived they are not floors in any mode.
What rescues them is not averaging but concentration: the near-divisor count has size $Y^{1/4}$ and
relative fluctuation $O(Y^{-1/8})$ (measured $-0.095$ over four decades, overdispersion $\approx2.4$
from divisor clustering), so the floors hold pointwise with their exponents and with
$1-O(Y^{-1/8})$ in place of their constants — and the constants are measurably violated at the
scales we compute at, at two thirds of $Y$ at $10^{8}$. A pointwise lower bound on the count itself
is unavailable: Proposition R1 shows it is equivalent to the divisor counts of the integers near
$Y$, which is the obstruction the paper is about. None of this weakens the case against the
project's target, because that target is *every* $Y$ and Lemma IO needs the floor only at
infinitely many $Y$; a method fast on a density-$1$ set and slow on a thin set fails the rule
already.

**Registered clauses: 4 of 7 carry a failing component, and three of the failures reverse my own
reasoning.** **C1 fails at both main scales** ($\mathrm{CV}=0.1498$, $0.1297$ against a registered
$\ge0.15$; the $10^{8}$ value is $0.01$ SE away and the threshold was arbitrary) — and **H1's first
half fails decisively at $10^{12}$ ($0.0627$)**, which is the section's main finding rather than a
defect: the count concentrates. **C3 fails at $10^{10}$** (mean $c=1.0135$ against a registered
$<1.00$) because I conflated $2\sqrt2Y^{1/4}$ with $\min_M[M+\mathbb E|\mathrm{ND}|]$, which differ
by $O(\ln M)$. **C4 fails in its comparative half, reversed** (per-piece CV $0.2441 >$ ND CV
$0.1498$). C2 holds at both scales (fractions $0.667$, $0.433$; medians $0.979$, $1.008$), C5 holds
(min $0.6486\le0.80$), C6 holds ($0$ of $3$), and **H1's second half holds** (fraction $0.625\ge0.30$).
Of my seven registered dispositions, three were wrong, all in the direction of expecting more
fluctuation than there is.

**Owed:** the $Y^{-1/8}$ law rests on three scales with a $1.5\sigma$ bar and an unexplained flat
overdispersion $\approx2.4$; the $M$-grid in $c(Y)$ stops at $3M^{\ast}$ (argmin never reached it);
and Lemma CC is stated for $\mathbb E_Y$ over a dyadic range, not for other measures on $Y$.
