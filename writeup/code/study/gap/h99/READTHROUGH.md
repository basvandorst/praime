# Read-through of the four manuscripts after the consistency pass (gapH99, 19:01 UTC, 25 Dec 2026)

Scope: `VERTEX_THEOREMS_25DEC.md` (VT, 320 lines), `FACET_THEOREMS_3D_25DEC.md` (F3, 179), `FACETS_ALL_D_25DEC.md` (FD, 154), `LOCATOR_THEOREMS_25DEC.md` (LT, 178) as they stand at 19:01 UTC, read in full. Line numbers from the live files. Checked: (a) the 29 fixes of `gapH98/CONSISTENCY.md` applied or not; (b) rendering hazards by script (control bytes, bare `|` inside `$...$` on table rows, emphasis markers touching `$`, `^*`, Unicode math, odd `$` counts); (c) internal contradictions and stale facts by reading; (d) arithmetic spot checks. Each item: file:line, old text, new text. Severity order.

## 0. Summary

- No control bytes remain in any file (grep for `[\x00-\x08\x0b\x0c\x0e-\x1f]`: 0 hits). No odd `$` counts, no `^*`, no Unicode math.
- Of the CONSISTENCY items, **19 applied, 10 not applied** (listed in Section 2). None of the unapplied ones is a wrong statement; they are stale header lists, two missing one-sentence remarks, and small wording.
- **Two rendering bugs** (bare `|v|` and `|S^{d-1}|` inside table-row math) and **nine emphasis–dollar contacts** that GitHub does not render as emphasis (Section 1).
- **Three internal contradictions** in wording (Section 3): F3 says in one sentence both that the truncation is no longer needed and that the untruncated form is "modulo the J head"; VT Corollary 2's referee note gives the shift with the opposite sign to Lemma 5's reciprocity and to Section 4; VT Theorem I.3 says "exactly when H ≥ R^(1/3+ε)" where the bound gives "as soon as H ≫ t log t".
- No constant is wrong. One numeric inconsistency of wording (LT: "miss by 0.001" against a miss of 0.0002).

## 1. Rendering (fix first; each is a GitHub rendering failure)

### 1.1 Bare pipe inside table-row math (table parser splits the cell)

F3:169. Old: `| Lemma 3b dual form $\|k_\xi/n\| \ge 1/(\sqrt2|v|)$ | proved; $55\,918$ characters, $0$ violations |`
New: `| Lemma 3b dual form $\|k_\xi/n\| \ge 1/(\sqrt2\,\lvert v\rvert)$ | proved; $55\,918$ characters, $0$ violations |`

FD:128. Old: `| $\ge 5$ | $d(d-1)/(d+1)$ | $|S^{d-1}|$ | — | — | nothing computed |`
New: `| $\ge 5$ | $d(d-1)/(d+1)$ | $\lvert S^{d-1}\rvert$ | — | — | nothing computed |`

(Also the `\|` norm bars in table rows F3:169 and VT:256 are consumed by the table parser into plain `|`, so the math shows absolute values instead of norms. Cosmetic; `\lVert ... \rVert` renders correctly inside a cell.)

### 1.2 Emphasis markers touching `$` (the CLAUDE.md rule; GitHub leaves the asterisks visible)

| file:line | old | new |
|---|---|---|
| VT:128 | `*$Q$-resonant*` | `$Q$*-resonant* ` → simpler: `$Q$-resonant` (drop the emphasis) |
| VT:215 | `**frozen for the mode $k$**:` | `**frozen for the mode** $k$:` |
| F3:113 | `*The distribution of sublattices of $\mathbb Z^m$*, Monatsh.` | `*The distribution of sublattices of* $\mathbb Z^m$, Monatsh.` |
| F3:119 | `**$\mu$-partition (proved).**` | `**Partition in** $\mu$ **(proved).**` |
| FD:103 | `**$E_d$ as a closed-orbit statement (proved, verbatim from $d = 3$).**` | `**Hypothesis** $E_d$ **as a closed-orbit statement (proved, verbatim from** $d = 3$**).**` → simpler: `**The closed-orbit form of** $E_d$ **(proved, verbatim from three dimensions).**` |
| FD:134 | `**Convergence of $J_d$ at $0$ for $d \ge 4$**:` | `**Convergence of** $J_d$ **at zero for** $d \ge 4$: |
| FD:136 | `**$J_4$ by Haar sampling on $Y_4$**:` | `**Haar sampling of** $J_4$ **on** $Y_4$: |
| FD:140 | `**A closed form for $I$, $J_3$**:` | `**A closed form for** $I$ **and** $J_3$: |
| LT:176 | `*On the order of $\zeta(1/2 + it)$*,` | `*On the order of* $\zeta(1/2 + it)$,` |

## 2. CONSISTENCY items not applied

Verified applied (19): F3 item 1 (paragraph repaired, Theorem R present), 2.1 ($j^{\ast}$), 2.3 (section 7 and the two status rows), 2.8 (cellwise sentence in F3:127 and FD:113); FD 2.2 all six spots, FD:125 $J_2$ digit; LT 2.4 (line 101 "same label", heading line 50, row 144 "refereed h88", $10^{-9}$), 2.5 (Lemma 3.5 and row 147), 2.6 (lines 9, 46–47, 61); VT 2.7 (lines 27, 305), 2.10 rows (306, 307).

Not applied (10):

1. **F3:3 header list.** Old: `sections 76, 82, 84, 87, 95 and 98 of` → New: `sections 76, 82, 84, 87, 95, 98 and, later, 106, 116, 118, 120, 121, 129 of`.
2. **FD:3 header.** Old: `four-dimensional data from [`../gap/h71/`](../gap/h71/) (section 107 of `GAP_25DEC.md`).` → New: `four-dimensional data from [`../gap/h71/`](../gap/h71/) (section 107 of `GAP_25DEC.md`), the small-$\mu$ bound in $d = 4$ from [`../gap/h90/`](../gap/h90/) (section 126).`
3. **LT:3 header.** Old: `97, 99, 100, 104 and 109 of` → New: `97, 99, 100, 104, 109, 113, 115, 119, 123 and 125 of`.
4. **LT:97 Corollary G heading.** Old: `sections 104, 109, 119).**` → New: `sections 104, 109, 113, 115, 119, 123).**`.
5. **VT:3 header.** Old: `sections 70, 72, 73, 77, 80, 89, 90, 92 of` → New: `sections 70, 72, 73, 77, 80, 89, 90, 92 and, later, 112, 114, 125, 130 of` (ten-digit $I$, Lemma 5B, Section 4a are in the body but not in the header).
6. **F3 Theorem A remark (item 2.9).** Insert after F3:96 (`...contribute $o(R^{3/2})$ to both sides by the tails. $\square$`): `*Remark (referee h83, section 116).* The model-side sum $\sum_vP_v$ converges at small $\mu$ because $P_{\rm facet} \le C\mu^2$ (h78/h87) and the orbit averages inherit the bound in the mean over directions; before that proof the statement had to be truncated at $|v| \le \eta^{-1}r^{1/2}$ with error $O(\eta)r^{3/2}$.` (See also 3.1 below, which the remark resolves.)
7. **LT:48 disc constant.** Old: `reproduces every digit of the published average "$3.453\ldots$" (section 69).` → New: `reproduces every digit of the published average "$3.453\ldots$" (section 69; real radii: at integer radii the average is lower by $\Delta(R, H) \approx -0.017$ at $R = 10^5$, [VT] Section 4a).`
8. **LT:52 transfer sentence.** Old: `the almost-all transfer is identical.` → New: `the almost-all transfer is Theorem B3 of [h84](../gap/h84/PROOF.md) (Chebyshev with constant $128K^2\delta^{-2}$ for the $K$-indicator truncation).`
9. **VT:26 asymptotic.** Old: `$P_{\rm edge}(\lambda) = \frac{8}{3\lambda^2}(1 + O(\lambda^{-1}))$ as $\lambda \to \infty$ (derived inside the reduction; checked to four digits at $\lambda = 128, 256, 512$).` → New: `$P_{\rm edge}(\lambda) = \frac{8}{3\lambda^2} + \frac{32}{3\lambda^4} + O(\lambda^{-6})$ as $\lambda \to \infty$ (exact from the closed form of h81, section 114; the closed form loses digits in double precision for $\lambda > 4000$, use the series there).` The present $O(\lambda^{-1})$ is true but contradicts the ten-digit computation one line below, which uses the $\lambda^{-4}$ term.
10. **VT:36.** Old: `may be weakened to $H = o(R)$.` → New: `may be weakened to $H = o(R)$ (real dilations; integer radii are Section 4a).`
11. (Optional, item 3 of CONSISTENCY) LT:144 keeps h84's constant `$(N_v - 1)^+ \le 2 + 4\lambda_v^{-1/2}$`; the referee's sharper `$1 + 4\lambda_v^{-1/2}$` is not used. Both valid; no change needed.

## 3. Internal contradictions and stale wording found in this read

### 3.1 F3:119, one sentence says both "no longer needed" and "modulo the J head"

Old (end of the $\mu$-partition paragraph): `which is now proved ($P_{\rm facet} \le C\mu^2$, h78/h87), so the truncation below is no longer needed in $d = 3$; it is kept as the form that generalises: Theorem A was stated for the sum truncated at $|v| \le \eta^{-1}r^{1/2}$ with error $O(\eta)r^{3/2}$, $\eta \to 0$ after $T \to \infty$ (referee h83); the untruncated form is modulo the $J$ head.`
New: `which is now proved ($P_{\rm facet} \le C\mu^2$, h78/h87), so the truncation of Theorem A at $|v| \le \eta^{-1}r^{1/2}$ with error $O(\eta)r^{3/2}$ (referee h83, section 116) is no longer needed in $d = 3$; the untruncated form of Theorem A holds. In $d \ge 4$ the truncated form of [`FACETS_ALL_D_25DEC.md`](FACETS_ALL_D_25DEC.md) Theorem $A_d$ remains the statement until $J_d < \infty$ is proved.`
Also "Theorem A was stated for the sum truncated" is false for this file: Theorem A at F3:94–95 is stated untruncated. The new sentence removes that claim.

### 3.2 VT:42, sign of the shift in the referee note against Lemma 5 and Section 4

VT:42 (Corollary 2 referee note): `$s_v = -(\bar p' \bmod q)/q + O(1/(qp'))$`. Lemma 5's reciprocity (VT:89, $a = -p'$, $b = q$) gives $\nu/n \equiv -p'/(qn) - \overline{(-p')}^{(q)}/q = +\bar p'^{(q)}/q + O(1/(qn))$, and Section 4 (VT:173) and LT:43 define $s_v = (p'^{-1} \bmod q)/q$ with the plus sign. The sign is a convention ($s \mapsto 1 - s$ preserves discrepancy, as VT:86 says), so nothing is wrong, but one file should not carry both.
New: `$s_v = (\bar p' \bmod q)/q + O(1/(qp'))$ (the sign convention of Section 4; the opposite orientation of $v$ gives $1 - s_v$, which preserves discrepancy)`.
Also in the same note: `this fails only for bounded $q$, $x = O(z)$` mixes conventions: with $z = Y^{0.41}$ (this file's band) $q \asymp Y^{0.08}$ at $x = z$ is not bounded; "bounded $q$" is the program band $z \asymp Y^{1/3}$. New: `this fails only for $x \ll Y^{1/3}$ (bounded $q$; the program's band start), where the count is $O(Y^{1/3})$ deterministically (Lemma 5B)`.

### 3.3 VT:40 Lemma 5B uses undefined symbols

`$Q_0$`, `$\delta'$`, `$\sigma = Y/x^2$` and `$L_p$` appear without definition in VT (they are h91's). Add one clause at the start: `(notation of [h91](../gap/h91/LEMMA5B.md): $L_p$ the length of the $p'$-interval of a cell, $\sigma = Y/x^2$ the slope, $\delta'$ the relative $\lambda$-width of the cell, $Q_0$ an absolute constant)`. Also Lemma 5B at line 40 cites Lemma 5 (line 80) before it is stated; CONSISTENCY §3 already suggested moving it after Lemma 5 with a one-line pointer in Corollary 2. Still open; harmless.

### 3.4 VT:225 "exactly when"

Old: `At the vertex scale $t \asymp R^{1/3}$ this is $o(1)$ exactly when $H \ge R^{1/3 + \varepsilon}$.` The bound $\sqrt{t\log H/H}$ is $o(1)$ as soon as $H/\log H \gg t$, e.g. $H = R^{1/3}(\log R)^2$, which VT:231 itself states ("not needed for $H \gg t\log t$"). New: `At the vertex scale $t \asymp R^{1/3}$ this is $o(1)$ as soon as $H \gg R^{1/3}\log R$, in particular for $H \ge R^{1/3 + \varepsilon}$.` Same phrase in the Section 4a status row (VT:260 "for $H \ge R^{1/3+\varepsilon}$") and VT:307 may stay (sufficient condition).

### 3.5 LT:35 and LT:111, "miss by 0.001"

The clause band is $0.153 \pm 0.013 = [0.140, 0.166]$ and the measured value is $0.1662$: the miss is $0.0002$, not $0.001$. New in both places: `miss by $0.0002$`. (If the registered band was written with other rounding, state the band's exact endpoints instead.)

### 3.6 Typos from the replacement script

- F3:153: `EMSS is stated for all $d \ge 3$; The exponent bookkeeping` → `EMSS is stated for all $d \ge 3$. The exponent bookkeeping`.
- LT:101: `hulls at scale $p/s^2$; Rows $s \le \ln Y$:` → `hulls at scale $p/s^2$. Rows $s \le \ln Y$:`.

### 3.7 FD:96 against FD:119 (possible confusion, no change required)

FD:96 says no registered test of Theorem $A_4$ has been run; FD:119 cites a registered per-direction exponent $3.62$ (section 126). Both true (section 126 registered the small-$\mu$ exponent of the per-direction model, not the hull-against-model comparison of Theorem $A_4$). Suggested clarification at FD:96: `no registered test of Theorem $A_4$ (hull against the per-direction model) has been run; the registered test of section 126 concerns the small-$\mu$ exponent of the model alone`.

### 3.8 LT:99 operation chain uses the leading term of $F$ only

The chain `$2 \times 2.189h^{1/6} \times 4.9 \times 2.90 \times 0.87$` drops the $-0.680$ of Theorem 2.2 and the implementation factor $1.07$–$1.18$; at $h = 6.5$ the leading term $2.99$ is $35$ % above the exact $F(6.5) = 2.221$, and the measured $F_p = 1.87$–$1.94$ is lower still. The paragraph does say the measured $2.0\cdot10^6$ operations lie below the chain's $2.3$–$2.7\cdot10^6$, so the text is honest; suggest adding `(leading term of $F$ only; with $F_p = 1.9$ and the implementation factor $1.1$ the chain gives $2.1\cdot10^6$ at $10^{12}$)` after "from the chain". Check: $2 \cdot 1.9 \cdot 4.9 \cdot 2.90 \cdot 0.87 \cdot 1.1 \cdot 10^4 \cdot 3.7 = 1.9\cdot10^6$; with $0.86$ and $1.07$: $1.8\cdot10^6$. State whichever factors the run used; the point is that the chain closes to within $10$ % once $F_p$ replaces $2.189h^{1/6}$.

## 4. Arithmetic spot checks (all pass)

| claim | check |
|---|---|
| LT:31 mean wheel gap $1/s_{31} = 6.54$ | $1/0.1528522 = 6.542$ |
| LT:74, VT:169 relative factor $16\varepsilon_0$ | $1/(0.09 \cdot 0.69253) = 16.04$ |
| LT:99 $54 \cdot 3.7 = 200$, $54 \cdot 5.2 = 281$ | matches "$200$–$280$" |
| F3:102 $t^2dt = \tfrac12 r^{3/2}\mu^{-5/2}d\mu$ | from $t = (r/\mu)^{1/2}$ |
| FD:11 exponents $2/3$, $3/2$, $12/5$ | $d(d-1)/(d+1)$ at $d = 2, 3, 4$ |
| VT:219 $M_v(k) = (A^2 + k_2^2)/n$ | $A^2 + k_2^2 = n(k_1^2n + 2k_1k_2N) + k_2^2(N^2 + 1)$ |
| VT:227 $\|k\cdot\alpha_v\| \ge 1/((4K+1)t)$ for $k_2^2 \le n/2$ | $(1/2)/(2Kt + 1) \ge 1/((4K+1)t)$ for $t \ge 2$ |
| VT:138 $Q = T^{1/63}$ gives $T^{-1/252}$ | $Q^{-1/4} = T^{-1/252}$, $Q^5T^{-1/12} = T^{-1/252}$ |
| VT:24 $\tfrac32 2^{2/3} - \tfrac3{20}2^{5/3} = 1.904881$ | $2.381102 - 0.476220 = 1.904881$ |

## 5. Cross-file consistency confirmed

- $I = 2.712521697793 \pm 3\cdot10^{-10}$ (VT:27, VT:305, LT:46), $2.7125216978$ (LT:9, FD:125): one value, two roundings. $I_B = 11.3576750531$ (LT:61), $11.357675$ (LT:9). $c' = 0.69253$, $c'_B = 2.899766$, $B/V = 4.187128$ everywhere.
- $J < \infty$ in $d = 3$: F3:37, F3:164, FD:118, FD:126, FD:152, FD:153 all say proved (h78/h87), compact regime $\mu^4$ (h93), overall $\mu^3$, thin regime open. No file still says "computed, not proved".
- $d = 4$: FD:94, FD:119, FD:134, FD:153 say compact regime proved (h90), thin open; F3:153 and F3:179 point to FD. Consistent.
- Step form of Corollary G: LT:50, LT:97, LT:101, LT:144, LT:153 all say proved modulo Theorem P's assembly via B1–B3, refereed h88. Consistent.
- Integer radii: VT Section 4a, VT:38, VT:293, F3:147, FD:138 consistent ($\Delta(R,H)$ negative, $N$-parametrisation transfers). LT:48 lacks the pointer (item 2.7 above).
- Labels "proved modulo routine assembly" carry the same definition in all four files (VT:5, F3:5, FD:5, LT:5).

## 6. Link targets

Every `../gap/...` link target cited in the four manuscripts exists on disk (checked at 19:02 UTC from `notes/` with a shell loop over all `](../gap/...)` links: 0 missing).
