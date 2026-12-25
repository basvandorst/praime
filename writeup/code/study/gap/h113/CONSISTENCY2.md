# Consistency pass 2: GAP_25DEC.md sections 131–145 against the manuscripts, the synthesis and the plan (gapH113, loops 761–764, 22:46 UTC, 25 Dec 2026)

Files checked: `GAP_25DEC.md` lines 1322–1484 (sections 131–145) and `gap/h94, h98–h110, h112`; `VERTEX_THEOREMS_25DEC.md` (VT), `FACET_THEOREMS_3D_25DEC.md` (F3), `FACETS_ALL_D_25DEC.md` (FD), `LOCATOR_THEOREMS_25DEC.md` (LT), `WINDOW_PARITY_25DEC.md` (WP) part 13, `PLAN_GAP_25DEC.md` (PL). Line numbers from `grep -n` on the live files. "Replace" means exact substring replacement; where a sentence must be added, the anchor is given.

Counts: (1) stale statements 12; (2) number conflicts 4 (one real, three cosmetic); (3) rendering 0; (4) dangling or loose references 3; (5) label mismatches 4.

## 1. Statements that sections 131–145 changed and that still read the old way

### 1.1 LT:166, open item 2 (count form of $M_R^{\rm hyp}$ refuted in 137)
Old: `2. $M_R^{\rm hyp}$: the near-dependent square-root pair count (section 97).`
New: `2. $M_R^{\rm hyp}$ in phase form (sections 137, 139): equidistribution of $2Ra_{v,k}\sqrt{\sigma_v} \bmod 1$ over the directions of a frequency cell, on average over cells; the count form of section 97 is refuted (near-resonant pairs number $1.4$–$4\,(T/H)D$), the same-inverse Farey family is harmless by size (Lemma A of h106), and van der Corput has no regime in the bulk.`

### 1.2 LT:160, status row for (V$'$)
Old: `| (V$'_{\rm hyp}$) = SC$^{\ast\ast}$ + $M_R^{\rm hyp}$ | open; data satisfy it with $\delta \to 1$ |`
New: `| (V$'_{\rm hyp}$) = SC$^{\ast\ast}$ + $M_R^{\rm hyp}$ (phase form); sharp every-prime form K$_6$ (Theorem E, [h100](../gap/h100/PROOF.md), refereed [h102](../gap/h102/REPORT.md)) | open; data satisfy (V$'$) with $\delta \to 1$, K$_6$ with Gaussian constant, the phase form with the full saving (cell test ratio $1.008$) |`

### 1.3 LT:127, mixed-cell paragraph carries 137 but not 139
Anchor: the sentence ending `so this is not a shifted-convolution problem and (V$'_{\rm hyp}$) stays two problems. Open.`
Add after it: `By fibres of the quadric integer $M$ ([h106](../gap/h106/PROOF.md), section 139): each direction has at most $d(q + a) + d(q - a) \ll T^\varepsilon$ same-inverse Farey partners, so the family's trivial bound is $\ll T^\varepsilon$ times the diagonal and no cancellation in it is needed for $H = o(T^{1-\varepsilon})$; the fibres $M = $ const are arithmetic progressions in $(p', p'')$, along which the phase moves by $18$–$530$ turns per step, so no derivative test applies; the direct cell test gives $\sum_c|A_c|^2 = 634.6$ against the diagonal $629.5$ at $H = 20$ (threshold $3147$).`

### 1.4 LT section 8 (lines 133–139) lacks the lower bound, Theorem W and the Li qualification
Anchor: after the bullet `**Two hulls, one window (section 45; 6/6).** ...` and before `Within the lattice model the law is also sharp:`.
Add a bullet: `- **Lower bound in the piecewise-linear model (sections 138, 142, 143; [h105](../gap/h105/THEOREM.md), refereed [h107](../gap/h107/REPORT.md)).** Every exact representation of the lattice points under the hyperbola over the band as a signed sum of polygons, exact or mod 2, has at least $\frac1{18}\sum_x\min(1, \sqrt Yx^{-3/2}) \ge Y^{1/3}/9$ edges, for every $Y > 4096$; pieces restricted to cosets or to lattices whose periods at the staircase have bounded cyclotomic rank $r$ keep the exponent ($E \ge Y^{1/3}/(9\sqrt{2 + r})$, Theorem L of [h110](../gap/h110/THEOREM.md)). The hull is not the model's optimum: free lines fit exactly $1.8$ times longer than hull edges and the minimal exact-fit partition uses $0.55\,V^+$ pieces (section 144), but finding them still walks the chain (section 145). **The bound is for the full count only** (Theorem W, section 141, [h108](../gap/h108/THEOREM.md)): the window shell $\{Y < xy \le Y + h\}$ has $\Theta(h\ln Y)$ pieces in the model, so the wall for the window parity is a uniformity statement (locating the band divisors of $h$ consecutive integers), not a geometric one. Prior art: Alcántara–Blanco–Criado–Santos 2025 and Balog–Bárány 2026 for the hull's order, Li 2026 for the piecewise-linear remark and for $D(N)$ in $N^{9/28+o(1)}$ expected time with the smoothing edge factored, a method outside the model whose edge step factors the candidates (section 142).`
Also LT:161 row `| Floor $x^{1/3}$ in the hull class | proved within the hull-walk class of section 38 of the log, given [VT] |` → `| Floor $x^{1/3}$ | proved in the piecewise-linear lattice-count model for the full count ([h105](../gap/h105/THEOREM.md), refereed h107; cosets h107, bounded-rank lattices h110); the window shell is polylog in that model (Theorem W, h108) |`.

### 1.5 PL:3, the score paragraph
(a) Old: `the every-prime statement needs one variance bound (V$'$), split into the short-interval twisted divisor problem SC$^{\ast\ast}$ and the Diophantine pair statement $M_R^{\rm hyp}$, both sharply posed and open (sections 86, 94, 97, 100);`
New: `the every-prime statement is one sixth-moment bound K$_6$ at integer $Y$, no continuity lemma (Theorem E, sections 133, 134, refereed), whose two-point case (V$'$) splits into the short-interval twisted divisor problem SC$^{\ast\ast}$ and the phase-form equidistribution $M_R^{\rm hyp}$ (the count form of section 97 is refuted), both sharply posed and open (sections 86, 94, 100, 137, 139);`
(b) Old: `What 43 means: no step toward polylog cost has been made; the $x^{1/3}$ wall is now a theorem-grade law with its constant, not beaten;`
New: `What 45 means: no step toward polylog cost has been made; the $x^{1/3}$ wall is a theorem-grade law with its constant, proved optimal up to a logarithm within the piecewise-linear lattice-count model for the full count (sections 138, 142, 143) and polylog for the window shell in that model, so the window wall is a uniformity statement (section 141); within the plan's rule it is not beaten, while for the full count Li 2026 reaches $N^{9/28}$ outside the model by factoring the edge (section 142);`

### 1.6 WP:222–229, the open list
(a) Numbering: items run `1, 2, 3, 4, 6, 5`; renumber `6.` → `5.` and `5.` → `6.`.
(b) Item 2. Old: `2. **$M_R^{\rm hyp}$** [97]: the weighted count of near-resonant direction pairs with $\|2a\sqrt{\sigma_v} - 2b\sqrt{\sigma_w}\| < C/H$; shares its floor coupling with Hypothesis M [79] and $M_R$ [86].`
New: `2. **$M_R^{\rm hyp}$ in phase form** [137, 139]: equidistribution of $2Ra_{v,k}\sqrt{\sigma_v} \bmod 1$ over a frequency cell on average over cells; the count form [97] is refuted by the same-inverse Farey families, which are harmless by size; van der Corput has no regime; the data show the full saving. The sharp every-prime target is K$_6$ [133, 134].`
(c) Item 3: keep; add `; the hyperbola hull's order is now in print (Alcántara–Blanco–Criado–Santos 2025, Balog–Bárány 2026) and unread beyond the abstracts [142]`.
(d) Item (now 5), $J_d$: add after `open for $d \ge 4$`: `; in $d = 4$ the compact regime is proved [126, 140] and the thin regime is proved for generic plane stacks only [135]; the registered census found every small-$\nu$ facet compact [135]`.
(e) Item (now 6), rung E: Old: `the only exit inside the lattice model, unchanged.` → New: `three sub-$Y^{1/3}$ routes refuted and the object identified as $D(Y) \bmod 4$ [136]; the lower bound $E \ge Y^{1/3}/9$ in the piecewise-linear model is for the full count [138, 142, 143], the window shell is polylog there [141]: the exit is a uniformity question (locating band divisors of $h$ consecutive integers), with no lower-bound technique in integer models with floor.`

### 1.7 WP:214, stale facts inside the first paragraph of part 13
(a) Old: `$I = 2.712520$ an exact union-of-arcs integral [68]` → New: `$I = 2.7125216978$ an exact union-of-arcs integral [68, 112, 114]`.
(b) Old: `$J_d < \infty$ proved only for $d = 2$ (the small-$\mu$ exponential bound of the first 3-d draft was a false Poisson heuristic; $P_{\rm facet} \approx 16\mu^4$ measured [106]).` → New: `$J_d < \infty$ proved for $d = 2, 3$ [118, 121] (the small-$\mu$ exponential bound of the first 3-d draft was a false Poisson heuristic [106]; the measured $16\mu^4$ is the compact law, Theorem R [129, 140]), and in $d = 4$ for the compact regime [126, 140].`

### 1.8 WP:216, Corollary G constants
Old: `$I_B = I + 8.6451534 = 11.357673$ exactly (Fubini reduction; ...), $c'_B = 2.89977$, $B/V = 4.18713$` → New: `$I_B = I + 8.6451534 = 11.357675$ (Fubini reduction; ...), $c'_B = 2.89977$, $B/V = 4.18713$` (only the $I_B$ digits change; $4.18713$ is the correct rounding of $4.187128$).

### 1.9 WP:218, "The every-prime statement"
Old (opening): `**The every-prime statement.** It needs one variance bound (V$'$): a power saving in the cluster large sieve, whose trivial bound has no logarithm [86].`
New: `**The every-prime statement.** Its sharp form is one sixth-moment bound K$_6$ in windows of integer $Y$, with a factor $\ln^5$ of slack and no continuity lemma (Theorem E [133], refereed [134]; the window law is Gaussian to order six in registered tests); its two-point case is the variance bound (V$'$): a power saving in the cluster large sieve, whose trivial bound has no logarithm [86].`
Old (mixed cells): `the exact obstruction is a Diophantine pair statement $M_R^{\rm hyp}$ on near-dependent square roots of rationals [97].` → New: `the exact obstruction is $M_R^{\rm hyp}$ in phase form [137, 139]; its count form [97] is refuted by the same-inverse Farey families, which are harmless by size.`

### 1.10 F3 status table (lines 166–185 of the file) has no row for Theorem R
Body line 37 cites Theorem R; the table does not. Add after the small-$\mu$ row (F3:166):
`| compact regime $\rho_J \le 1$: $P_{\rm facet} \le C\mu^4$ (Theorem R, ring lemma $w^3$, Morse point $e^{i\pi/3}$, $\rho_{\ast} = 0.6204$); overall $\le C\mu^4 + C'\mu^3$ | proved ([h93](../gap/h93/PROOF.md)); refereed [h104](../gap/h104/REPORT.md): holds, no fix; compact law $14\mu^4$ measured with exponent $4.00$ |`

### 1.11 FD:119 and FD:134, label of the $d = 4$ compact regime
The referee (h104, section 140) grades h90's Proposition A "proved with constants to check". FD:119 `the compact regime $\rho_J \le \rho_c$ is $\ll \mu^2$ ($2 > 8/5$; [h90](../gap/h90/PROOF.md))` → add `, refereed [h104](../gap/h104/REPORT.md): holds with constants to check`. FD:134 `(the compact regime is done for $d = 4$, h90)` → `(the compact regime is done for $d = 4$, h90, refereed h104; generic plane stacks of the thin regime, h94)`.

### 1.12 GAP:1336 (section 133) says `Referee pending (h102); no score change until it reports.`
Section 134 is the referee. Append to that sentence: ` (done: section 134, holds after two fixes, no point)`. Likewise GAP:1412 (section 138) `Score decision after the referee.` → `Score decision after the referee: section 142, no point.`

## 2. Numbers in two places

### 2.1 Real: $Y^{-1/756}$ in h100 against $Y^{-1/1512}$ everywhere else
`gap/h100/PROOF.md:5`: `proved only $\mathrm{Var} \ll \mu^2 Y^{-1/756}$, Theorem P`. Theorem P (LT:84, GAP:973) states the exceptional fraction $\le 128\delta^{-2}\mathrm{Var}_{\rm int}V/\mu^2 \ll \delta^{-2}Y_0^{-1/1512}$, i.e. $\mathrm{Var}/\mu^2 \ll Y^{-1/1512}$; h100's own line 17 and section 133 say density $Y^{-1/1512}$, consistent with that. The $1/756$ has no source (it is the exponent of $\mathrm{sd}/\mu$ squared... no: $(Y^{-1/1512})^{1/2} = Y^{-1/3024}$; $1/756 = 2/1512$ would be the variance if $1/1512$ were the standard-deviation saving, which it is not). Fix h100:5 to `$\mathrm{Var} \ll \mu^2Y^{-1/1512}$` (append a one-line correction to the repo copy rather than editing the fork's text).

### 2.2 Cosmetic, consistent: hull edge counts
Section 138: $165, 998, 6068, 33\,013$ at $Y = 10^6, 10^8, 10^{10}, 10^{12}$. Section 144: $165, 430, 998, 6068$ at $10^6, 10^7, 10^8, 10^{10}$. h107: $2460$ at $10^9$. All agree where the $Y$ coincide; the $Y$ sets are labelled. No change.

### 2.3 Cosmetic: facet-class count in the 4-d census
Section 135: $1 + 2 + 2 + 12 = 17$ facet classes ("17 facet classes in all"); h104 REPORT.md:21 says "all 15 facet classes" while its own line 74 lists $1 + 2 + 2 + 12$ and "3 and 14" ($= 17$). The referee's "15" is a slip; section 135 is right. Optional: a one-line note in the repo copy of h104.

### 2.4 Cosmetic: $I_B$, $c'$, $B/V$ spellings
$I_B$: WP:216 `11.357673` is the only live stale value (item 1.8); GAP:1133, 1138, 1228 are dated sections (leave). $c'$: `0.69253` (LT, VT, WP, PL) and `0.692543` (VT:28, GAP) are the same number rounded; no change. $B/V$: `4.18713` (WP, GAP:1228) and `4.187128` (LT:61, GAP:1328) agree to the digits shown.

### 2.5 Checked and consistent
Section 141's table ($39, 39, 45, 68$ pieces at $Y = 10^6, 10^8, 10^8, 10^{10}$ with $h = 14, 18, 20, 23$) matches h108 THEOREM.md:44–47 exactly. Section 133's moments match h100 section 2. Section 139's $634.6/629.5$ and $633.5$ match h106. Section 144's $89, 238, 555, 3252$ and $165, 430, 998, 6068$ match h109. Section 145's $89, 238, 555$ match h112.

## 3. Rendering (all six notes and the plan)
- Control bytes `[\x00-\x08\x0b\x0c\x0e-\x1f]`: 0 in every file.
- Literal `%%` left by printf: none (the two "98 %" and "0–20 %" of section 145 came out as single `%`).
- Doubled backslashes from printf in sections 131, 132, 134, 140, 143, 145: none; `\ll`, `\lfloor`, `\mu`, `\nu` are single.
- Unbalanced `$` in lines 1322–1484: one line with an odd count (1332), but the `$` is inside a code span (`` `$` ``), fine.
- Bare `|` inside table math: none in the new sections (the one table, section 135, has `longest row$/\lambda_1$`, which is fine).
- Emphasis touching `$`: none in the new sections.

## 4. Dangling or loose references
- GAP:1450 (section 142): `as sections 38 and 307 already record` — 307 is a *line* number (it lies in section 20, "Prior art that changes section 4: the hull is not a floor"). New: `as sections 20 and 38 already record`.
- VT:266 → "section 138 of the log": exists and says what is claimed. FD:119 → 135, LT:115 → 133, LT:127 → 137: all exist and match.
- GAP sections 133 and 138 point forward to "pending" referees that have since reported (item 1.12).
- `gap/h111` does not exist yet (fork running at 22:46); nothing cites it in the repo. `gap/h113` (this file) is not yet copied.

## 5. Labels
- Section 135 says "$\ll \mu^2$ **proved** for generic plane stacks"; h94 PROOF.md:16 labels Theorem T "proved with constants to check". Use the fork's label: GAP:1350 header and body `proved for generic plane stacks` → `proved (constants to check) for generic plane stacks`; same in FD:119 (item 1.11).
- Section 140 / FD: h90's Proposition A is "proved with constants to check" per h104; FD:119 and FD:134 say "proved" (item 1.11).
- Theorem W (141), Theorem L (143) and the vertical-width criterion (145) are labelled proved and have **no referee file**; add `(unrefereed)` to the three labels, as Theorem E and the lower bound carried before their referees.
- Section 133's "Referee pending" and 138's "Score decision after the referee" are resolved (item 1.12). No "refereed" claim in 131–145 lacks its file: h102, h104, h107 exist; the lower bound's "refereed [h107]" in VT:266 and GAP:1442 is backed by `gap/h107/REPORT.md`.

## 6. Outside scope, one sentence each
The referee of Theorem R (h104) found a typo in h93's level-set table ($34.7$, not $25.2$, at $\rho = 0.80$); the repo copy `gap/h93/PROOF.md` still has $25.2$. WP:231 "Added since 44" and the new "Added since 45" both stand; the header of part 13 says 22:40 UTC, fine.
