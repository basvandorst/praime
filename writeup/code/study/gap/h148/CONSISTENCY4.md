# Fourth consistency pass (loops 949–952, fork h148, 03:32 UTC, 26 Dec 2026)

Scope: GAP_25DEC.md sections 159–180 and header; PLAN_GAP_25DEC.md line 3; WINDOW_PARITY_25DEC.md part 13; LOCATOR_THEOREMS_25DEC.md sections 7 (Theorem E, status rows) and 9; THEOREM_K_26DEC.md (all). Method: every range, share and constant recomputed by hand (section F); every link and every file named in a `Files:` line tested on disk; every loop range of sections 140–180 listed; grep for superseded ranges, K$_6$ remnants, "pending" markers, Unicode, emphasis touching `$`, unbalanced `$$`.

Result: **0 wrong numbers, 9 stale statements (3 of them K$_6$ remnants), 2 notation conflicts, 3 wording issues, 1 missing caveat, 1 unassigned loop range, 0 broken links, 0 missing files, 0 markdown faults.** Replacement texts below are drop-in.

## A. Stale statements (apply)

A1. **WINDOW_PARITY_25DEC.md line 239, "What 47 means", last sentence.** Says "The last five points need either K$_6$ or the phase form". Section 176 replaced K$_6$ by K$_8$.
Replace `need either K$_6$ or the phase form of $M_R^{\rm hyp}$ (every prime)` by `need either K$_8$ at the scale $T\ln(A/z)$ [176], now a bound on the shift-coupled residual $Q$ alone [175], or the phase form of $M_R^{\rm hyp}$ (every prime)`.

A2. **WINDOW_PARITY_25DEC.md line 235, "Added at 46", last clause** `the exact constant stays almost-every (K$_6$)`.
Replace by `the exact constant stays almost-every (K$_6$ as then stated; restated as K$_8$ in [176])`.

A3. **WINDOW_PARITY_25DEC.md line 233, "Added since 45"**, `Theorem E: the every-prime law is one sixth-moment bound K$_6$ at integer $Y$, no continuity lemma, Gaussian to order six registered, refereed (no point)`. Historical paragraph; keep, add the pointer:
Replace `refereed (no point)` by `refereed (no point; the order corrected to eight at the scale $T\ln(A/z)$ in [176])`.

A4. **WINDOW_PARITY_25DEC.md line 226, open item 2, last clause** `the pure (depth-phase) part is Theorem H, pending [h120]`. Theorem H was refereed [162] and applies to the depth channel of $V$ [163, 168]; the single-$Y$ picture moved on [165–178].
Replace by `the depth channel (about $80$ % of $\mathrm{Var}(V - \mu)$) is bounded for its smooth part by Theorem H [159, refereed 162, applied through the response law 168–169]; what remains at a single $Y$ is the shift-coupled residual $Q$ [175], for which the every-$Y$ law is K$_8$ [176]; on the bottom of the band the constant is a theorem (Theorem K [178])`.

A5. **LOCATOR_THEOREMS_25DEC.md line 177, last clause** `the pure part $P$ is the subject of Theorem H (h120, pending)`.
Replace by `the pure part $P$ is bounded in its smooth part by Theorem H ([h120](../gap/h120/PROOF.md), refereed [h128](../gap/h128/REPORT.md)); after sections 159–168 the decomposition $V = \mu + P + \mathrm{Mix}$ is not the carrier of $V - \mu$ (Mix contains $-P$ statistically), and the current frame is the edge identity and the response law of the paragraph above`.

A6. **LOCATOR_THEOREMS_25DEC.md line 123, sentence** `K$_6$ is the sixth-order form of SC$^{\ast\ast}$ below (six-tuples $n_1 + n_2 + n_3 = n_4 + n_5 + n_6$ ...)` and **line 125** `which are also the two-point case of K$_6$`.
Replace the first by `K$_8$ is the eighth-order form of SC$^{\ast\ast}$ below (eight-tuples $n_1 + \dots + n_4 = n_5 + \dots + n_8$ with the square-root sum within $1/H$, twisted by $e(2k_1R(\cdots))$; decoupling on the parabola fails by the factor $T/H$ in the domain)`; the second by `which are also the two-point case of K$_8$`.

A7. **GAP_25DEC.md section 178, last paragraph** `(the manuscript revision is in progress, h146)`: done in section 180. Replace by `(manuscript revised in section 180)`.

A8. **GAP_25DEC.md section 177** calls Theorem K "**unconditional for $\eta < 1/51$**" (header and Consequence paragraph). It is modulo the pair, the vertex law, and Lemma D, which section 178 and the manuscript mark unrefereed. Append to the Consequence paragraph: `(Section 178: "unconditional" means no conjectural input; the statement is still modulo the pair $(1/6, 2/3)$ and the vertex law, and Lemma D is unrefereed, referee h147 running.)`

A9. **GAP_25DEC.md section 171, header and Computed paragraph**, `$\max|k^{\ast}| = \gamma^{-1/3}$ within $3$ % at all scales` and the proposed lemma. Section 177's finer scan found $30$ at $R = 300$ ($6$ % over) and $69$ at $R = 1000$ ($9.5$ % over) and refuted the lemma. Append to the Computed paragraph: `(Superseded: the finer scan of section 177 gives $\max|k^{\ast}|^3\gamma \to 4/3$, i.e. $\max|k^{\ast}| \approx 1.10\,\gamma^{-1/3}$, and refutes the lemma; Lemma D gives $1.145\,\gamma^{-1/3}$.)`

## B. Notation conflicts (apply)

B1. **Step count symbol.** Section 169 writes the identity with $\kappa_v(k_v - 1)$; section 172 and THEOREM_K item 4 with $\kappa_eK_e$ ($K_e$ = steps); WINDOW_PARITY line 237 writes `$\sum_eE_e(1 - \kappa_ek_e) + O(1)$`, which is neither (lower-case $k_e$ without the $-1$). Replace in WINDOW_PARITY line 237 by `$V - \mu = \sum_e(1 - \kappa_eK_e) + 1 - c^{\prime} + O(Y^{-1/6}\ln Y)$ with $K_e$ the step count of edge $e$ [169, end term exact in 172]`.

B2. **Piece count symbol.** Sections 170–174 of the log write $P^{\prime}$ (to keep $P$ for the pure part); THEOREM_K writes $P$. Fine inside each document; add one clause to THEOREM_K Section 7.3, first mention: `(written $P^{\prime}$ in the log, where $P$ is the pure part of the fluctuation)`.

## C. Wording (apply)

C1. **THEOREM_K line 26** `so the top third of the band, $x > Y^{4/9}$, is outside its reach`. With the ceiling $X \le Y^{2/5}$ everything above $Y^{2/5}$ is outside the route even conjecturally: three fifths of the band in log measure, not one third. Replace by `so everything above $X = Y^{2/5}$, three fifths of the band in log measure (and in particular the top third, $x > Y^{4/9}$), is outside its reach even under the exponent-pair conjecture`. Same fix in Section 7.4 *Ceiling* (`no exponent pair reaches the top third of the band ($X > Y^{4/9}$) by this route` → `no exponent pair reaches past $X = Y^{2/5}$ by this route; the top third ($X > Y^{4/9}$) is out in any case`) and in the status row `Ceiling $X \le Y^{2/5}$ ... the top third of the band is out of reach of this route` → `three fifths of the band ($x > Y^{2/5}$) are out of reach of this route`. Open item 4 is already correct ("the band between $Y^{2/5}$ and $Y^{4/9}$ is covered by neither route").

C2. **GAP section 174** lists `$P^{\prime}/R^{4/3} = 0.284, 0.43, 0.280, ...$` with the outlier $0.43$ at $R = 128$ unexplained; h138's table shows $R = 128$ run at the coarse grid ($32\,000$) only, and the manuscript omits it silently. Add after the list in 174: `(the $R = 128$ value is from the coarse grid only and not converged; the manuscript omits it)`.

C3. **GAP section 159, Consequence paragraph** and **section 163, Reading paragraph** carry claims withdrawn in 163 and 168 without an inline marker (sections 133–134 got one in 176). Append to 159: `(The claims "Theorem H bounds a quantity that does not enter $V - \mu$" and "the equivalence is vacuous" are withdrawn in sections 163 and 168.)` Append to 163: `("Not Voronoi" for the long-period channel is withdrawn in section 168: it is the chord-length oscillation of the $n < 100$ directions.)`

## D. Missing caveat (apply)

D1. **LOCATOR status row (V$'_{\rm hyp}$), line 166** says `Gaussian moments to order six at $10^8$–$10^{12}$`. Section 176: at $10^{11}$ kurtosis $3.43$ and $M_6/{\rm sd}^6 = 23.5$ against $15$, at $10^{12}$ $2.69$ and $10.7$; registered K1, K3 failed in opposite directions, "inconclusive". Replace by `Gaussian moments to order six at $10^8$–$10^{10}$ (registered); at $10^{11}$–$10^{12}$ consistent with Gaussian plus sampling noise, inconclusive (section 176)`. WINDOW_PARITY line 218 ("Gaussian to order six in registered tests") is fine as it stands.

## E. Loop and label checks

E1. Loop ranges of sections 140–180, sorted: 710–714, 727–730, 731–736, 737–742, 743–748, 749–754, 755–760, 761–764, 765–768, 769–774, 781–786, 787–790, 791–796, 797–802, 803–808, 809–814, 815–820, 821–824, 825–830, 831–834, 835–840, 841–844, 845–850, 851–856, 857–862, 863–868, 869–876, 877–880, 881–886, 887–890, 891–896, 897–902, 903–908, 909–912, 913–918, 919–924, 925–928, 929–934, 941–944. No overlap. **Unassigned: 775–780** (between section 149's 769–774 and section 152's 781–786; presumably the fork h116 stopped by the safeguard, section 153, which names no loops). Suggest adding `(loops 775–780, not run)` to the header of section 153. Not yet recorded in the log: 935–940 (h145, running), 945–948 (h147, running), 949–952 (this pass).

E2. Headers 150, 153, 173, 180 carry no loop range by design (web check, safeguard note, main-session manuscript records). Section 158 (third pass) has 821–824. Fine.

E3. Labels: every section 159–180 names its label (proved / derived / computed / registered / refuted / recalled). Two places to tighten: section 168 "Consequence (derived; mean-field identity verified to 0.90, not proved)" is fine; section 177's "unconditional" is A8. The GAP header increment list and PLAN line 3 both say "refereed twice" for Theorem K: correct (h134 on the proof, h142 on the manuscript), with Lemma D outside both.

E4. Score: 47 in GAP header, PLAN line 3, WINDOW_PARITY part 13 header, LOCATOR Theorem K row, sections 178–180. Consistent.

E5. Cross-references checked and right: section 38 (affine invariance) for the vertex law in affine-invariant form; 133–134 Theorem E; 137, 139 lockstep fibres; 152, 154 squares and spectrum; 165 corrected by 166 and 167; 156 corrected by 161; ranges 1/72 (166) → 1/103 (170) → 1/61.5 (171) → 2/135 refereed / 1/51 with Lemma D (178), each later section naming what it supersedes. THEOREM_K line 24 "corrects section 165" and 7.4 "(Section 166 stated $Y^{1/3 - 1/21}$ through the invalid step; the exponent survives, by Bound B)" are right.

## F. Arithmetic recomputed (all agree)

- $R = 2x^{3/2}/\sqrt Y$ at $x = Y^{1/3 + \eta}$: $R \asymp Y^{3\eta/2}$; $\gamma = Y/x^3 = Y^{-3\eta}$; $\gamma^{-1/3} = Y^{\eta}$; $\rho \asymp Y^{-\eta}$.
- Bound A, refereed ($\mathrm{Var}(a) \le W \asymp Y^{3\eta/2}$, sub-block loss $m^{\prime 2/7}$ with $m^{\prime} = Y^{\eta}$): relative error exponent $\eta + \tfrac{3\eta}{4} - \tfrac12(\tfrac1{21} + \tfrac{4\eta}{7}) + \tfrac{\eta}{7} = \tfrac{45\eta}{28} - \tfrac1{42}$; zero at $\eta = 28/1890 = 2/135$. ✓ Without sub-blocks: $\tfrac{41\eta}{28} = \tfrac1{42}$ at $\eta = 2/123 = 14/861 = 1/61.5$. ✓
- Bound A with Lemma D ($\mathrm{Var}(a) \le 1.145\,Y^{\eta}$, $m^{\prime} = Y^{\varepsilon}$): $\eta + \tfrac{\eta}{2} - \tfrac1{42} - \tfrac{2\eta}{7} = \tfrac{17\eta}{14} - \tfrac1{42}$; zero at $14/714 = 1/51 = 7/357$. ✓
- Bound B: $\log_YP^{\prime} + \eta < \tfrac1{21} + \tfrac{4\eta}7$ with $P^{\prime} = Y^{2\eta}$: $\eta < 7/357 = 1/51$ ✓; $Y^{3\eta}$: $1/72$ ✓; $Y^{9\eta/2}$: $14/1449 = 1/103.5$ ✓ (log says $1/103$, rounded).
- Ceiling under $(\varepsilon, 1/2 + \varepsilon)$, $\delta = 1/6 + \eta/2$: Bound B $3\eta < 1/6 + \eta/2$ gives $\eta < 1/15$, $X \le Y^{2/5}$ ✓.
- Shares of $\mu$ in log measure: $6\cdot2/135 = 8.9$ %, $6/51 = 11.8$ %, $6/103 = 5.8$ %, $6\cdot14/861 = 9.8$ % ✓.
- Lemma D (own check): the body $k^2\gamma + |y| \le t$ has area $\tfrac83t^{3/2}\gamma^{-1/2}$; the lattice $(k, n - k\beta^{\prime})$ has determinant $1$; Minkowski needs area $\ge 4$, i.e. $t \ge (3/2)^{2/3}\gamma^{1/3} = 1.3104\,\gamma^{1/3}$ ✓; hence $|k^{\ast}| \le \sqrt{t/\gamma} = (3/2)^{1/3}\gamma^{-1/3} = 1.1447\,\gamma^{-1/3}$ ✓ (this $k$ is below $W = 3/\sqrt\gamma + 3$ for $\gamma \le 1$ ✓). The $\gamma$-shift constant $3.93\,\gamma^{1/3}/m^{\prime} = 5.7\,\rho/m^{\prime}$ with $\rho = 0.6925\,\gamma^{1/3}$ ✓. Status-table $\mathrm{Var}(a) = 0.41\,\gamma^{-1/3}$ equals section 174's $0.256\,R^{2/3}$ with $R^{2/3} = 2^{2/3}\gamma^{-1/3}$ ✓. $W = 1.5R + 3 = 3/\sqrt\gamma + 3$ ✓.
- End term $1 - c^{\prime} = 0.3075$: $12.70 + 0.307 = 13.00$ ✓. Bottom-block excess $1.24$–$1.26$ (manuscript) = $+24$–$26$ % (section 166) ✓.

## G. Markdown and files

- Control bytes: 0 in all five notes. Emphasis touching `$`: 0 in the five notes within scope (the 39 hits in GAP are all `**...**` followed by a space before `$`, allowed). Unicode: only `ő` (Erdős) and the arrow `→` in "score 46 → 47" (section 178 header), the same form as the GAP header's "5 → 47"; left as is. `$$` balanced in GAP 159+ (8) and THEOREM_K (50).
- Links: every `../gap/hNN/...` link in GAP 159–180, THEOREM_K, LOCATOR, WINDOW_PARITY resolves (directories and files). Every file named in a `Files:` line of sections 159–180 exists in its h-folder (the large json/npz left in scratch are declared as such in 167, 168, 179).

## H. Not changed, by design

Sections 166, 170, 171, 173 state ranges and ceilings later superseded; each later section names what it supersedes, and section 180 lists the final form. The THEOREM_K placeholder "(h145)" and open item 1 (h147) wait for the running forks.
