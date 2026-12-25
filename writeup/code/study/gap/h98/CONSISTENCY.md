# Cross-manuscript consistency pass (gapH98, 18:53 UTC, 25 Dec 2026)

Scope: `VERTEX_THEOREMS_25DEC.md` (VT), `FACET_THEOREMS_3D_25DEC.md` (F3), `FACETS_ALL_D_25DEC.md` (FD), `LOCATOR_THEOREMS_25DEC.md` (LT) against `GAP_25DEC.md` sections 101–130. Line numbers from `grep -n` on the live files at 18:53 UTC. Items are ordered by severity. Each item gives old text and new text; "replace" means exact substring replacement.

## 0. Recomputed constants (mpmath, 20 digits; script at the end)

| quantity | from | value | manuscripts |
|---|---|---|---|
| $I$ (current) | log 114 (h81 closed form) | $2.712521697793 \pm 3\cdot10^{-10}$ | VT 27, 305 say $2.7125216975 \pm 4\cdot10^{-10}$ (h76, log 112): consistent (difference $2.9\cdot10^{-10}$) but superseded; FD 125 has the current rounded value $2.7125216978$; LT 9, 46 say $2.712520$ |
| $C_v = 2I/\pi^2$ | | $0.549671818$ | VT 28 $0.549672$ ok |
| $c' = 2^{1/3}C_v$ | | $0.692543094$ | VT 28, 43; LT 46, 98 $0.69253$ ok |
| $4I/\pi$ | | $3.453689892$ | VT 28, 38 $3.45368$ ok; VT 241 $3.453690$ ok |
| $I_B = I + 8.64515335534330$ | log 109 piece + current $I$ | $11.357675053$ | LT 9, 60 say $11.357673 \pm 10^{-5}$ (built on $I = 2.712520$); log 119 independent $11.357675$: the two agree once the ten-digit $I$ is used |
| $C_B = 2I_B/\pi^2$ | | $2.301546160$ | LT 60 $2.301546$ ok |
| $c'_B = 2^{1/3}C_B$ | | $2.899766454$ | LT 9, 60, 97, 143 $2.899766$ / $2.89977$ ok |
| $B/V = I_B/I$ | | $4.187127816$ | LT 60 $4.187130$ (6th decimal stale; from the $10^{-5}$ inputs); LT 63 $4.187$ ok |
| $C_3 = J/(2\zeta(3))$, $J = 1.1779$ | | $0.489952$ | F3 32 "$0.4900 \pm 0.0004$" ok |
| $36J_4/\pi^4$ | $J_4 = 1.76$ / $1.83$ | $0.6505$ / $0.6763$ | FD 82, 127 ok ($5\zeta(4)/2 = 2.705808$, FD "2.70581" ok) |
| $(6/\pi^2)(18/5)$ | | $2.18854$ | LT 38 "$2.189$" ok |
| $\zeta(2/3)/\zeta(4/3)$ | | $-0.679706$ | LT 38 "$-0.680$" ok |
| $\rho_3 = (2/3^{3/2})^{1/2}$, $\pi\rho_3^2$ | | $0.620403$, $1.209200$ | F3 36, FD 119 ok |
| $\rho_4 = (3^{3/2}/16)^{1/3}$ | | $0.687365$ | FD 119, log 126 ok |
| $J_2 = I/2$ | | $1.3562608489$ | FD 125 says $1.3562608488 \pm 2\cdot10^{-10}$: last digit off by one, inside the stated error; replace by $1.3562608489$ |

No constant is wrong beyond its stated error. The only live discrepancy is the two spellings of $I$ (h76 vs h81) and the $I_B$ built on the old $I$.

## 1. Corrupted paragraph in F3 (severity: text is unreadable; fix first)

F3 lines 35–44 ("**End laws.**" paragraph) were written through a path that interpreted backslash escapes: every `\rho` became CR+`ho` (now a line break), every `\rm` became a line break+`m`, `\approx` became BEL (0x07)+`pprox`, `\varepsilon` became VT (0x0b)+`arepsilon`. Confirmed with `cat -v` (lines 37–44 show `^G` and `^K`; lines 38–44 begin with `ho`, `m all`, `m facet`). The other three files are clean (no tabs, no control bytes, no lines starting with a cut escape).

Replace F3 lines 37–44 (from "(proved: three non-collinear lattice points" to "beyond $400$ is $0.00008$.") by this single paragraph:

```
(proved: three non-collinear lattice points span a triangle of area at least $1/2$, and a triangle inside a disc of radius $\rho$ has area at most $(3\sqrt3/4)\rho^2$, so the first non-empty section has area at least $2\pi/(3\sqrt3)$). The Poisson heuristic for the right side is $\exp(-1.209^2/(4\pi\mu)) = \exp(-0.1164/\mu)$, but it is **false** as a bound: measured $P_{\rm all\,empty}(0.02) = 0.0285$ against the heuristic $0.0030$, because lattices with a short vector (68 % of the all-empty samples have $\ell_1 < 0.5$) are stacks of lines whose empty probability decays like a power (local exponent $1.4$). $P_{\rm facet}$ itself is far smaller: measured $P_{\rm facet} \approx 16\mu^4$ on $[0.02, 0.2]$ (local exponents $3.5, 3.9, 4.0$; $2.5\cdot10^{-6}$ at $0.02$), and every small-$\mu$ facet sample has its glue vector within angle $O(\mu)$ of the shortest lattice vector: a frozen-direction resonance (computed, [`../gap/h72/`](../gap/h72/)). The convergence of $J$ at $0$ needs $P_{\rm facet} = O(\mu^{3/2 + \varepsilon})$; **this is proved**: $P_{\rm facet} \le C\mu^2$ ([h78](../gap/h78/PROOF.md), refereed [h87](../gap/h87/REPORT.md)), so $J < \infty$ rigorously (the head below $0.02$ contributes $3.5\cdot10^{-4}$, inside the error of Lemma 0). Sharper: in the compact regime $\rho_J \le 1$ the bound is $\le C\mu^4$ (Theorem R, [h93](../gap/h93/PROOF.md): ring lemma $w^3$, circumradius Morse point at $e^{i\pi/3}$), overall $P_{\rm facet} \le C\mu^4 + C'\mu^3$; the measured $16\mu^4$ is the compact law, and the thin-regime share grows from $0.11$ to $0.23$ as $\mu$ falls to $0.02$ (exponent between $3$ and $4$, open; section 129 of the log). Large $\mu$ (computed): $1 - P_{\rm facet}(\mu) \sim \mu^{-0.83}$ on $[5, 400]$, $1 - P(400) = 0.0050$; the tail of $J$ beyond $400$ is $0.00008$.
```

(Changes beside the repair: "which the proved route cannot give; J's head is now proved ... the earlier text said computed" replaced by a clean statement; Theorem R added, which the body did not mention although status row 171 does.)

## 2. Stale labels

### 2.1 F3 Lemma 2, wrong $j^{\ast}$ formula (log 116 fixed FD only)

F3 line 61. Old:
`$j \le j^{\ast} := \lceil \rho_{\rm cov}(L_v')^2/(2\pi\mu)\rceil$, $\rho_{\rm cov}$ the covering radius, because a disc of radius $\ge \rho_{\rm cov}$ meets every coset`
New:
`$j \le j^{\ast} := \lceil \rho_{\rm cov}(L_v')^2/(2\mu)\rceil$, $\rho_{\rm cov}$ the covering radius, because the section of plane $j$ has radius $\rho_j' = \sqrt{2(j + \varphi)\mu}$ (area $2\pi(j + \varphi)\mu$) and a disc of radius $\ge \rho_{\rm cov}$ meets every coset`
(The area is $\pi\rho'^2 = 2\pi(j+\varphi)\mu$, so $\rho'^2 = 2(j+\varphi)\mu$; the $\pi$ does not belong in $j^{\ast}$. FD line 42 has the right form $\lceil\rho_{\rm cov}^2\mu^{-2/(d-1)}/2\rceil$, which for $d = 3$ is $\rho_{\rm cov}^2/(2\mu)$. The following estimate $j^{\ast} \ll n^{1/2}/(\ell_1^2\mu)$ is unchanged.)

### 2.2 FD section 6, "convergence of $J_d$": $d = 3$ still "computed, not proved"

FD line 118. Old:
`- $d = 3$ (**computed, not proved**): $P^{(3)} \approx 16\mu^4$ on $[0.02, 0.2]$; the proved bound $P^{(3)} \le P_{\rm all\,empty}$ does not decay fast enough (section 106; [`../gap/h72/`](../gap/h72/)).`
New:
`- $d = 3$ (**proved**): $P^{(3)}(\mu) \le C\mu^2$, $a = 2 > 3/2$ ([h78](../gap/h78/PROOF.md), refereed [h87](../gap/h87/REPORT.md): Fourier confinement of the glue, one-dimensional dichotomy, sweep contradiction); in the compact regime $\rho_J \le 1$ even $\le C\mu^4$ (Theorem R, [h93](../gap/h93/PROOF.md)), overall $\le C\mu^3$; measured $16\mu^4$ on $[0.02, 0.2]$ is the compact law (sections 118, 121, 129).`

FD line 119, three spots. Old: `the natural conjecture is $P^{(d)}(\mu) \asymp \mu^{a_d}$ with $a_d$ an integer or half-integer depending on $d$ ($a_2 = 4$ proved, $a_3 = 4$ computed)` → New: `the natural conjecture is $P^{(d)}(\mu) \asymp \mu^{a_d}$ ($a_2 = 4$ proved; $a_3 \in [3, 4]$: compact regime $4$ proved sharp, thin regime between $3$ and $4$)`.
Old: `**Open for $d \ge 3$.** Theorems $B_d$, $C_d$ are stated with $J_d$ assumed finite; for $d = 3$ the computed head below $\mu = 0.02$ is $3.5\cdot10^{-4}$ of $J_3$.` → New: `**Open for $d \ge 4$.** For $d = 4$ the compact regime $\rho_J \le \rho_c$ is $\ll \mu^2$ ($2 > 8/5$; [h90](../gap/h90/PROOF.md)) and the thin regime $\rho_J > \rho_c$ is open; the registered per-direction exponent at $r = 40$–$90$ is $3.62$ (section 126). Theorems $B_d$, $C_d$ are stated with $J_d$ assumed finite for $d \ge 4$.`
Also in line 119 the general-$d$ bullet says `This all-empty probability ... gives no exponent $a > 2d/(d+1)$.` Keep, but add after it: `For $d = 3$ and the compact regime of $d = 4$ the proof runs through the glue confinement instead (h78, h90).`

FD line 134 (open list item 1). Old: `1. **Convergence of $J_d$ at $0$ for $d \ge 3$**: ... Without it Theorems $B_d$, $C_d$ are conditional on a finite constant for $d \ge 3$; with it the only citation left is EMSS.` → New: `1. **Convergence of $J_d$ at $0$ for $d \ge 4$**: a proof of $P^{(d)}(\mu) = O(\mu^a)$, $a > 2d/(d+1)$, in the thin regime $\rho_J > \rho_c$ (the compact regime is done for $d = 4$, h90). Without it Theorems $B_d$, $C_d$ are conditional on a finite constant for $d \ge 4$; with it the only citations left are EMSS and Schmidt.`

FD line 126 ($d = 3$ table row). Old: `$B_3$, $C_3$ modulo EMSS; $J_3$ head computed` → New: `$B_3$, $C_3$ modulo EMSS; $J_3 < \infty$ proved (h78/h87)`.

FD line 153. Old: `| $J_d$ convergence at $0$ | proved $d = 2$; computed $d = 3$; open $d \ge 4$ |` → New: `| $J_d$ convergence at $0$ | proved $d = 2, 3$ (h78/h87; compact regime $\mu^4$ by h93); $d = 4$ compact regime proved (h90), thin regime open; open $d \ge 5$ |`.

FD line 111 heading of Theorems $B_d$, $C_d$: `and the convergence of $J_d$` → `and, for $d \ge 4$, the convergence of $J_d$`.

### 2.3 F3 section 7 "Higher dimensions (conjecture)" predates FD

F3 line 158–160. Old (end of paragraph): `the constant $C_d$ has not been computed and the exponent bookkeeping has not been checked for $d \ge 4$. Label: conjecture.` → New: `The exponent bookkeeping is checked for $d = 2, 3, 4$ and the theorems $A_d$, $B_d$, $C_d$ are written in [`FACETS_ALL_D_25DEC.md`](FACETS_ALL_D_25DEC.md) (modulo EMSS, Schmidt's sublattice count for $d \ge 4$, and $J_d < \infty$ for $d \ge 4$); $C_4(r) = 0.65$–$0.675$ at $r = 27$–$90$, the limit not claimed. Label: see that note.`
F3 line 185. Old: `| integer radii, pointwise statement, $d \ge 4$ | not covered; $d \ge 4$ law stated as a conjecture |` → New: `| integer radii, pointwise statement | not covered (integer $N$: 5/5, [h86](../gap/h86/DERIVATION.md)) |` and add a row `| $d \ge 4$ | [`FACETS_ALL_D_25DEC.md`](FACETS_ALL_D_25DEC.md): Theorems $A_d$–$C_d$ modulo EMSS, Schmidt, $J_d < \infty$ ($d \ge 4$) |`.
Also F3 line 159 normalises $\mu_d = r^{(d-1)/2}|v|^{-(d+1)/2}$ "up to the normalisation of $\mu$": consistent with FD line 20; fine.

### 2.4 LT: step form "stays derived" contradicts its own heading and status row

LT line 100 (end of the proof of Corollary G). Old: `The step form stays derived, since the integer-average law for $B$ is not a theorem.` → New: `The step form has the same label by Theorems B1–B3 of [h84](../gap/h84/PROOF.md) (refereed [h88](../gap/h88/REPORT.md)), whose row tail uses Lemma B4, $B(N) \ll N^{4/9}$ deterministic.`

LT line 143 (status row of Theorem 3.2). Old: `| Theorem 3.2, boundary law, $c'_B = 2.899766$ | proved modulo the vertex assembly ([h84](../gap/h84/PROOF.md), Theorems B1–B2: deterministic per-direction bound $(N_v - 1)^+ \le 2 + 4\lambda_v^{-1/2}$, count as a sum of indicators; referee pending); $I_B$ computed to $10^{-5}$ |` → New: `| Theorem 3.2, boundary law, $c'_B = 2.899766$ | proved modulo the vertex assembly ([h84](../gap/h84/PROOF.md), Theorems B1–B2: deterministic per-direction bound $(N_v - 1)^+ \le 1 + 4\lambda_v^{-1/2}$, count as a sum of indicators; refereed [h88](../gap/h88/REPORT.md), holds after fixes); $I_B$ computed to $10^{-9}$ (Lemma 3.3 with the ten-digit $I$) |`
(The sharper constant $1 + 4\lambda^{-1/2}$ is the referee's, log 123, 0 violations in $10^5$ samples; h84's proof uses $2 + 4\lambda^{-1/2}$, both valid.)

LT line 49 (Theorem 3.2 heading). Old: `**Theorem 3.2 (boundary-count law; derived from the same direction sum, constant computed; sections 104, 109).**` → New: `**Theorem 3.2 (boundary-count law; proved modulo the vertex assembly, Theorems B1–B2 of [h84](../gap/h84/PROOF.md), refereed [h88](../gap/h88/REPORT.md); constant computed; sections 104, 109, 119, 123).**`
LT line 51: `the almost-all transfer is identical` → `the almost-all transfer is Theorem B3 of h84 (Chebyshev constant $128K^2\delta^{-2}$ for the $K$-indicator truncation)`.

### 2.5 LT Lemma 3.5 finite-size: "power law" wording against log 119/123

LT line 65. Old: `The integrand of $I_B$ behaves like $1.886\lambda^{-5/6}$ at $0$, so the directions below the smallest $\lambda$ present in a finite hull remove a share $\sim\lambda_{\min}^{1/6}$:` → New: `The integrand of $I_B$ behaves like $1.886\lambda^{-5/6}$ at $0$; the slow factor is not a power law but a band-end term from the smallest denominators at $x \asymp z$ (section 119, referee 123): $B_{\rm model}/B_{\rm law} = 1 - (\kappa_B - 2.656(2/\sqrt N)^{1/6})/(c'_B\ln(A/z))$ with $\kappa_B = 1.9052$ and $C_H = 1.05409 = (4\sqrt2/3)(-\zeta(1/2)/\zeta(3/2))$ the coefficient of the per-slope deficit $D_B \sim C_H\lambda^{-1/2}$ ($0.813, 0.849, 0.868, 0.883$ at $10^9$–$10^{16}$):`
Row 146: `| Lemma 3.5, finite-size factor $0.80$–$0.89$ | computed |` → `| Lemma 3.5, finite-size factor $0.80$–$0.89$ | derived form (band-end term, h84/h88), constants computed |`.

### 2.6 LT constants built on the six-digit $I$

LT line 9 (abstract). Old: `$I = 2.712520$, $I_B = I + 8.6451534 = 11.357673$` → New: `$I = 2.7125216978$, $I_B = I + 8.6451534 = 11.357675$`.
LT line 46. Old: `I = \int_0^\infty\lambda^{-1/3}P_{\rm edge}(\lambda)\,d\lambda = 2.712520 \pm 10^{-5},$$` → New: `I = \int_0^\infty\lambda^{-1/3}P_{\rm edge}(\lambda)\,d\lambda = 2.712521697793 \pm 3\cdot10^{-10},$$` and append after the display: `(closed form of $P_{\rm edge}$ for $\lambda \ge 8$ and exact tail series, [h81](../gap/h81/); sections 112, 114)`.
LT line 60. Old: `I_B = I + 8.64515335534330 = 11.357673 \pm 10^{-5}, \qquad C_B = \frac{2I_B}{\pi^2} = 2.301546, \qquad c'_B = 2.899766, \qquad \frac{B}{V} = \frac{I_B}{I} = 4.187130` → New: `I_B = I + 8.64515335534330 = 11.3576750531 \pm 10^{-9}, \qquad C_B = \frac{2I_B}{\pi^2} = 2.301546, \qquad c'_B = 2.899766, \qquad \frac{B}{V} = \frac{I_B}{I} = 4.187128` and add to the sentence after it: `; the independent mpmath route of [h84](../gap/h84/) gives $11.357675$`.
LT line 47: `The constant $4I/\pi = 3.45368$ for the disc reproduces every digit of the published average` — add `(real radii; at integer radii the average is lower by $\Delta(R, H) \approx -0.017$ at $R = 10^5$, [VT] Section 4a)`.

### 2.7 VT: two spellings of $I$

VT line 27. Old: `$I = 2.7125216975 \pm 4\cdot10^{-10}$ (computed: exact-in-$s$ reduction, [h76](../gap/h76/); earlier` → New: `$I = 2.712521697793 \pm 3\cdot10^{-10}$ (computed: closed form of $P_{\rm edge}$ for $\lambda \ge 8$ with the exact tail series $8/(3\lambda^2) + 32/(3\lambda^4) + 768/(5\lambda^6) + 73216/(21\lambda^8)$, [h81](../gap/h81/), section 114; $2.7125216975 \pm 4\cdot10^{-10}$ by the exact-in-$s$ reduction of [h76](../gap/h76/), section 112; earlier`.
VT line 305. Old: `| Lemma 0: tail $8/(3\lambda^2) + 32/(3\lambda^4)$; $I = 2.7125216975 \pm 4\cdot10^{-10}$ | derived (second term computed); computed |` → New: `| Lemma 0: $P_{\rm edge}$ closed form for $\lambda \ge 8$, tail series to $\lambda^{-8}$; $I = 2.712521697793 \pm 3\cdot10^{-10}$ | proved (convexity lemma, h81); computed by two routes agreeing to $3\cdot10^{-10}$ |`.
VT line 26: `$P_{\rm edge}(\lambda) = \frac{8}{3\lambda^2}(1 + O(\lambda^{-1}))$ as $\lambda \to \infty$ (derived inside the reduction; checked to four digits at $\lambda = 128, 256, 512$)` → `$P_{\rm edge}(\lambda) = \frac{8}{3\lambda^2} + \frac{32}{3\lambda^4} + O(\lambda^{-6})$ as $\lambda \to \infty$ (exact from the closed form of h81; the closed form loses digits in double precision for $\lambda > 4000$, use the series there)`.

### 2.8 FD Theorem $C_d$: the cell-refinement sentence (to-do of log 116)

FD line 113, proof of Theorems $B_d$, $C_d$. Old: `and for general $K$ the $\mathrm{SL}(d-1, \mathbb R)$-invariance of Haar on $Y_d$, which makes the Haar average of $\mathcal F_d$ at the grid $[A_vL_v', A_v\sigma_v']$ independent of the section ellipsoid. $\square$` → New: `and for general $K$ the $\mathrm{SL}(d-1, \mathbb R)$-invariance of Haar on $Y_d$, which makes the Haar average of $\mathcal F_d$ at the grid $[A_vL_v', A_v\sigma_v']$ independent of the section ellipsoid. The invariance is applied cellwise: partition $S^{d-1}$ into direction cells on which the affine data $A_v$ and $K_g$ vary by $o(1)$ (continuity of the principal radii on the compact $\partial K$), freeze $A_v$ and $K_g$ at a point of each cell (the error is $\omega(\eta) \to 0$ per direction, as in the $\mu$-partition), apply $E_d$ on the cell to $\Phi = \mathcal P_d(\mu_i, A\,\cdot)$, and let the cell diameter tend to $0$ after $T \to \infty$. $\square$`
Same sentence belongs in F3 Theorem C (line 134): after `independent of the ellipse's shape;` insert `(applied cellwise on direction cells where $A_v$ and $K_g$ vary by $o(1)$, with $A_v$ frozen per cell and the cell diameter sent to $0$ after $T \to \infty$)`.

### 2.9 F3 Theorem A truncation note

F3 line 126 (end of μ-partition) says the truncation "is no longer needed in $d = 3$; it is kept as the form that generalises" — fine. But F3 Theorem A (line 101–103) itself is stated untruncated with no remark. Insert after the proof of Theorem A (line 103): `*Remark (referee h83, section 116).* The model-side sum $\sum_vP_v$ converges at small $\mu$ because $P_{\rm facet} \le C\mu^2$ (h78/h87) and the orbit averages inherit the bound in the mean over directions; before that proof the statement had to be truncated at $|v| \le \eta^{-1}r^{1/2}$ with error $O(\eta)r^{3/2}$.` (Status row 179 is fine.)

### 2.10 VT status table lacks rows for Lemma 5B and Section 4a

VT table lines 302–317: add after row 307 (Lemma 5): `| Lemma 5B (inner end of the hyperbola band, no Weil) | proved, elementary ([h91](../gap/h91/LEMMA5B.md)); the two regimes overlap for every cell |` and after row 313 (Theorem 4): `| Section 4a: Lemmas I.1–I.2, Theorem I.3, Theorem I (integer radii of the disc) | see the table of Section 4a; non-frozen class unconditional for $H \ge R^{1/3+\varepsilon}$, registered 3/3 |`.
VT line 36 (Theorem 1): `For the disc of radius $1$ the condition $H = o(R^{1/3})$ may be weakened to $H = o(R)$.` — fine for real $r$; add `(real dilations; integer radii are Section 4a)`.

## 3. Cross-references

- VT line 38, Corollary 1: already points to "Section 4a, Theorem I" (fixed in log 130). OK.
- VT line 40, Lemma 5B placed between Corollary 1 and Corollary 2 cites "Lemma 5" before it is stated (line 80). Harmless; could move Lemma 5B after Lemma 5 (line 94) and leave a one-line pointer in Corollary 2.
- VT line 201 (Section 4a sources) cites "sections 79, 93, 124, 127, 128 of the log": correct.
- F3 line 3 cites sections "76, 82, 84, 87, 95 and 98"; the small-μ proof, Theorem R and the integer-N test (sections 118, 121, 129, 120) are cited inline but not in the header: add `; later: 106, 116, 118, 120, 121, 129`.
- F3 line 154 cites `[h86](../gap/h86/DERIVATION.md)`: file exists (checked by the main session's copy; not re-verified here).
- FD line 3 "four-dimensional data from h71 (section 107)": add `; small-μ in $d = 4$ from [`../gap/h90/`](../gap/h90/) (section 126)`.
- FD line 94 cites h90 for the $d = 4$ compact regime: OK.
- LT line 3 lists sections up to 109; add `113, 115, 119, 123, 125` (row tail, its referee, B theorems, their referee, Lemma 5B).
- LT line 96 Corollary G heading cites sections 104, 109, 119: add 113, 115, 123.
- LT Theorem P (line 81) cites `h59 section 2` for Theorem L_hyp: consistent with VT Theorem 3′.
- LT line 100 "Full proof: h80, referee h82": OK. "The pair count for rows $s > x^{1/4}$ ... $o(x^{1/3})$": consistent with log 115.
- F3 line 61 and FD line 42 cite "Lemma 2 of the plane manuscript" for threshold perturbations: OK.

## 4. Status-table rows against body text

| file:row | row says | body says | fix |
|---|---|---|---|
| F3:171 | small-μ proved, Theorem R | body lines 35–44 corrupted and says "which the proved route cannot give" | item 1 |
| F3:185 | $d \ge 4$ conjecture | FD has the theorems | item 2.3 |
| FD:152 | $J_d < \infty$ proved for $d = 2, 3$ | FD:118 "computed, not proved", FD:119 "Open for $d \ge 3$", FD:134 "for $d \ge 3$", FD:126 "head computed" | item 2.2 |
| FD:153 | computed $d = 3$ | contradicts FD:152 | item 2.2 |
| LT:152 | step form proved via B3, refereed h88 | LT:100 "step form stays derived", LT:143 "referee pending", LT:49 "derived" | item 2.4 |
| LT:142 | vertex law "$I$ computed" | LT:46 $I = 2.712520 \pm 10^{-5}$ while VT/FD have ten digits | item 2.6 |
| VT:305 | $I = 2.7125216975$ | FD:125 $2.7125216978$ (log 114 current) | item 2.7 |
| VT:260 | Theorem I "derived; non-frozen class proved modulo assembly for $H \ge R^{1/3+\varepsilon}$" | VT:239 same | consistent |
| F3:154 | integer $N$ 5/5 | FD:138 "transfers for fixed μ as in $d = 2, 3$" | consistent |

## 5. Minor wording

- F3 line 5 "Recalled: ... no web access was available": still true for the EMSS citation; fine.
- FD line 130: "If the same holds for $d = 4$, the limit $C_4$ is a little above $0.675$" labelled heuristic: fine.
- LT line 35: query rate "$0.1529$" vs $s_{31} = 0.1528522$: fine.
- LT line 98 ops chain "$2 \times 2.189h^{1/6} \times 4.9 \times 2.90 \times 0.87 \approx 54$": $2\cdot2.189\cdot4.9\cdot2.90\cdot0.87 = 54.1$. OK.
- VT line 44 "measured $3 \pm 1$ at a split of the band (h69)": OK.
- VT line 138 "$Q = T^{1/63}$ ... $T^{-1/252}$": $Q^{-1/4} = T^{-1/252}$ and $Q^5T^{-1/12} = T^{5/63 - 1/12} = T^{-1/252}$. OK.

## 6. Script

```python
from mpmath import mp, mpf, pi, zeta, sqrt, cbrt
mp.dps = 20
I = mpf('2.712521697793'); Cv = 2*I/pi**2; cp = cbrt(2)*Cv
IB = I + mpf('8.64515335534330'); CB = 2*IB/pi**2; cpB = cbrt(2)*CB
print(Cv, cp, 4*I/pi, IB, CB, cpB, IB/I)
print(mpf('1.1779')/(2*zeta(3)))
for J4 in ('1.76', '1.83'): print(36*mpf(J4)/pi**4)
print(6/pi**2*mpf(18)/5, zeta(mpf(2)/3)/zeta(mpf(4)/3))
print(sqrt(2/(3*sqrt(3))), cbrt(3*sqrt(3)/16), pi*2/(3*sqrt(3)), I/2)
```
Output (20 digits, rounded here): $C_v = 0.5496718182$, $c' = 0.6925430942$, $4I/\pi = 3.4536898916$, $I_B = 11.3576750531$, $C_B = 2.3015461596$, $c'_B = 2.8997664538$, $B/V = 4.1871278163$, $C_3 = 0.4899518$, $C_4 = 0.6504526 / 0.6763229$, $2.1885375667$, $-0.6797064837$, $\rho_3 = 0.6204032394$, $\rho_4 = 0.6873648185$, $\pi\rho_3^2 = 1.2091995762$, $I/2 = 1.3562608489$.
