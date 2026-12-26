# CONSISTENCY7: seventh pass over GAP_25DEC.md sections 209–220, the three synthesis notes and THEOREM_K_26DEC.md

Fork h183, loops 1122–1125, 26 Dec 2026. Scope: sections 209–220 (204–206 re-read for what 213–219 changed), WINDOW_PARITY_25DEC.md part 13, LOCATOR_THEOREMS_25DEC.md section 9 (rows 166, 168, 169; paragraphs 175, 177), PLAN_GAP_25DEC.md line 3, THEOREM_K_26DEC.md ("What Theorem K is not", open items). Every old text below was checked to occur exactly once in its file (loop 1125). Counts: A 8, B 2, C 2 (one constant to fix), D 5, E 0.

Replacement texts are for a Python `str.replace` with the old text verbatim.

---

## A. Contradictions

**A1. Section 209 not marked superseded.** Its range $1/18$ rests on the chain $\sum_k|A_k|^2 \le \lambda_{\max}\Delta X$; section 213 measured that this chain bounds $\sum_k|A_k|^2$ by a factor $1.8\cdot10^5$ ($X = Y^{0.45}$) and $7.9\cdot10^6$ ($X = \sqrt Y$) too much, so the range is void. Section 212 carries a superseded marker; 209 and 210 do not.

File: `GAP_25DEC.md`
Old:
```
what is missing is the proof of $\Delta \ll |B|(1 + m)$ for $X < Y^{5/12}$. Score **47**.
```
New:
```
what is missing is the proof of $\Delta \ll |B|(1 + m)$ for $X < Y^{5/12}$. *(Superseded by section 213: the chain $\sum_k|A_k|^2 \le \lambda_{\max}\Delta X$ bounds $\sum_k|A_k|^2$ by a factor $10^5$–$10^7$ too much, since the Cauchy–Schwarz step over $\nu$ wastes the decay of the weights; the range $1/18$ is void, and the large-sieve constant of the curve is the wrong object. The three predictions stand as measurements.)* Score **47**.
```

**A2. Section 210 likewise.**

File: `GAP_25DEC.md`
Old:
```
whether that loss is real or an artefact of taking a maximum over cells is the next question (h175). Score **47**.
```
New:
```
whether that loss is real or an artefact of taking a maximum over cells is the next question (h175). *(Superseded with section 209: by section 213 the large-sieve constant does not control $\sum_k|A_k|^2$.)* Score **47**.
```

**A3. Section 213's header consequence "o(μ) on the whole band" is refuted in 214 (cell-1 dominance does not generalise), 215 and 218, but 213 carries no marker.**

File: `GAP_25DEC.md`
Old:
```
`anatomy.py`, `lags.py`, `crossings.py`, json. Numbers in the NOTE.
```
New:
```
`anatomy.py`, `lags.py`, `crossings.py`, json. Numbers in the NOTE. *(The whole-band consequence is refuted in sections 214 and 215: the cell-$1$ share of $82$ % was the share of $\sum A_k^2$ at one $Y$, the cells $k \ge 2$ carry as much, and the count over all Farey crossings gives the order of $\mu$, not $o(\mu)$. The localisation of cell $1$ and the Fresnel law are confirmed [214, 218].)*
```

**A4. Narrow-passage count: 215 says $0.30Y^{1/3}$ ("measured $0.32, 0.31$" at $Y = 10^{12}$); 216 measures $0.44Y^{1/3}$ at $10^{10}$ (P2 fails); 218 measures $0.43$–$0.45$ at $10^{11}$ and quotes a block integral $0.55$.** The formula $(3/\pi^2)K_0^2 \cdot 0.75Y/X^2 = 0.2986\,Y^{1/3}$ is the asymptotic count of Farey fractions times sweeps (C-check below); the measured label counts differ between $Y$ and between codes (h177 counts narrow labels only, h178/h180 all labels, $955$ of $960$ narrow). The constant is not settled and 215 should not state one number.

File: `GAP_25DEC.md`
Old:
```
$+$ a sum over $0.30Y^{1/3}$ narrow passages, each
```
New:
```
$+$ a sum over $\asymp Y^{1/3}$ narrow passages ($0.30Y^{1/3}$ by the asymptotic Farey count $(3/\pi^2)K_0^2 \times 0.75Y/X^2$; measured $0.31$–$0.32$ at $Y = 10^{12}$ here, $0.44$ at $10^{10}$ and $0.43$–$0.45$ at $10^{11}$ in sections 216 and 218: the constant is open), each
```

**A5. 215's "the incoherent residual $Q$ of section 185 is now identified: it is the narrow-passage sum" is withdrawn as a statement in 218 (kept as a heuristic), but 215 still asserts it.**

File: `GAP_25DEC.md`
Old:
```
The incoherent residual $Q$ of section 185 is now identified: it is the narrow-passage sum, $0.3Y^{1/3}$ terms of size $1$ with arithmetic phases, whose variance $0.0255T^2\ell$ is their square-root cancellation on average. Score **47**.
```
New:
```
The incoherent residual $Q$ of section 185 looks like the narrow-passage sum, $\asymp Y^{1/3}$ terms of size $1$ with arithmetic phases, whose variance $0.0255T^2\ell$ would be their square-root cancellation on average; the referee withdrew this as a statement (section 218: $\sum_x\psi(Y/x)$ and $C_{\rm tilt}$ nearly cancel, $-214$ against $-203$, so neither is a component of $V - \mu$ alone), and it stands as a heuristic. Score **47**.
```

**A6. Section 217 says the part $k \le K_0^{3/4}$ is negligible because its passages have "size $O(\log)$".** For $k \le k_1 = 0.44\gamma^{-1/6} = Y^{1/12}$ (at the top) the passages are resolved Fresnel bumps of size up to $\gamma^{-1/2} = Y^{1/4}$, not $O(\log)$; their total is bounded by 215's resolved bound $0.36Y^{1/3 - \eta/4}$, and only the narrow range $k \in [Y^{1/12}, Y^{1/8}]$ is $O(\log)$ per passage. The conclusion survives, the reason does not.

File: `GAP_25DEC.md`
Old:
```
The part $k \le K_0^{3/4}$ is negligible trivially ($\sum\varphi(k) \approx Y^{1/4}$ passages of size $O(\log)$).
```
New:
```
The part $k \le K_0^{3/4} = Y^{1/8}$ is negligible: the resolved passages $k \le k_1 = Y^{1/12}$ are covered by the Fresnel bound $0.36Y^{1/3 - \eta/4}$ of section 215, and the narrow passages with $Y^{1/12} < k \le Y^{1/8}$ number $\sum\varphi(k) \approx Y^{1/4}$ per sweep and have size $O(\log)$ each.
```

**A7. LOCATOR paragraph "The pointwise constant at a single $Y$" (line 177) ends at sections 204–205 and still names the $L^1$ factor $K_0$ as the obstruction without the Fresnel picture or Theorem N; row (V$'_{\rm hyp}$) (line 166) has Theorem N but not Theorem S.** Reconciliation of the two descriptions: the $K_0$ minimiser cells of $\{Y/x^2\}$ are the Farey passages of 215; the $L^1$ factor is the cost of summing passages by absolute values; Theorem N is the same obstruction written exactly, with the passages' phases $2\sqrt{YL}$.

File: `LOCATOR_THEOREMS_25DEC.md`
Old:
```
there the marginal part is settled by Huxley's theorem and the tilted part $C$ is open (sections 204, 205).
```
New:
```
there the marginal part is settled by Huxley's theorem and the tilted part $C$ is open (sections 204, 205); in the passage picture (sections 215–219; [h177](../gap/h177/PROOF.md), refereed [h179](../gap/h179/REPORT.md); [h180](../gap/h180/NOTE.md); [h181](../gap/h181/PROOF.md)) the $K_0$ cells are the Farey passages, the resolved ones are Fresnel bumps $\gamma^{-1/2}k^{-3/2}F(kc_0)$ with the Voronoi phase $c_0 = \{2\sqrt{YL}\}$ and are $o(\mu)$ trivially, the smooth-cell piece $S$ is $o(\mu)$ by Theorem S (219, unrefereed), and the $L^1$ factor $K_0$ is the cost of summing the narrow passages by absolute values: Theorem N (216) is the same obstruction written exactly, $\asymp Y^{1/3}$ random-regime phases $e(2m\sqrt{Y(nk + j)/k})$ with Farey weights, beyond every differencing method (217).
```
File: `LOCATOR_THEOREMS_25DEC.md`
Old:
```
$\asymp Y^{1/3}$ random-regime phases with Farey weights (section 217: no differencing method applies),
```
New:
```
$\asymp Y^{1/3}$ random-regime phases with Farey weights (section 217: no differencing method applies), the smooth-cell piece $S = \sum(1 - a_x) - \sum\rho$ closed by Theorem S, $|S| \le 1.0(0.75Y/X^2 + 6) + 1.6K_0 + 3T_0$ at every $Y$ (section 219, [h181](../gap/h181/PROOF.md), unrefereed, Lemma E computed),
```

**A8. WINDOW_PARITY "What 47 means": a stray "Earlier form:." left by the edit of 05:55, and the $K_0$-obstruction sentence not reconciled with Theorem N; also "the smooth-cell piece $S$ is the last small input (h181)" is now Theorem S [219].**

File: `WINDOW_PARITY_25DEC.md`
Old:
```
the smooth-cell piece $S$ is the last small input (h181). Earlier form:. So 48 unconditional needs more than exponent-pair progress:
```
New:
```
the smooth-cell piece $S$ is $o(\mu)$ on the whole band by Theorem S [219, unrefereed, Lemma E computed], so $V - \sum\rho = -C_{\rm tilt} + o(\mu)$ at every $Y$ and 48 is Theorem N and nothing else. In the earlier wording: 48 unconditional needs more than exponent-pair progress:
```
File: `WINDOW_PARITY_25DEC.md`
Old:
```
the top third needs a bound that does not pay the $L^1$ factor $K_0$ of the minimiser cells of $\{Y/x^2\}$, the single obstruction behind every route we have, stated as a Fourier box, as Farey intervals and as Bohr sets [197, 200, 206]. Of 49,
```
New:
```
the top third needs a bound that does not pay the $L^1$ factor $K_0$ of the minimiser cells of $\{Y/x^2\}$, the single obstruction behind every route we have, stated as a Fourier box, as Farey intervals and as Bohr sets [197, 200, 206], and in exact form as Theorem N: the cells are the Farey passages, the $L^1$ factor is the cost of summing the narrow passages by absolute values, and the cancellation needed is among their phases $2\sqrt{YL}$ [215–217]. Of 49,
```

---

## B. Stale labels

**B1. Section 215's "What is proved is an exact reduction" predates the referee (218) and Theorem S (219).**

File: `GAP_25DEC.md`
Old:
```
What is proved is an exact reduction: tilted part $=$
```
New:
```
What is proved (refereed in section 218 with corrections: passages are unions of up to three runs, the counts corrected, the smooth-cell piece $S$ added and closed by Theorem S in 219) is an exact reduction: tilted part $=$
```

**B2. LOCATOR Theorem K row (line 168): the label "proved modulo the exponent pair $(1/6, 2/3)$ and the vertex law in affine-invariant form" is the discrepancy route's; for the Farey route, which now gives the row's range $1/27$, the vertex law is not an input (section 200) and Vaaler's construction is (207).**

File: `LOCATOR_THEOREMS_25DEC.md`
Old:
```
proved modulo the exponent pair $(1/6, 2/3)$ and the vertex law in affine-invariant form; refereed [h134]
```
New:
```
proved modulo the exponent pair $(1/6, 2/3)$ and, on the discrepancy route, the vertex law in affine-invariant form (on the Farey route Vaaler's construction instead, the vertex law not an input: sections 200, 207); refereed [h134]
```

Checked and right: Theorem S "unrefereed" (219, 220) until h182; the clock label of 217 ($05{:}53$); section 212 marked superseded; 216 "stated, not claimed"; 218's labels. Loops: 1065–1070 h172, 1071–1072 h173, 1073–1076 h174, 1077–1078 main, 1079–1084 h175, 1085–1089 h176, 1090 main, 1091–1098 h177, 1099–1102 h178, 1103–1106 h179, 1107–1112 h180, 1113 main (217), 1114–1117 h181: no overlap, no gap; 1118–1121 unused (noted in 220's "next free loop" convention: the next fork should start at 1126).

---

## C. Arithmetic

All checked: $\mathrm{rms}\,F = \sqrt{2\zeta(3)/(8\pi^2)} = 0.174495$ (215, 218: $0.1745$, $0.17449$ right); narrow count $(3/\pi^2)\times1.31\times0.75 = 0.2986\,Y^{1/3}$, independent of $X$ (right as the asymptotic Farey count; the measured $0.31$–$0.45$ are label counts, see A4); resolved bound exponent $5/12 - (1/3 + \eta)/4 = 1/3 - \eta/4$ (right); Theorem S exponent $\max(\eta, 1/3 - 2\eta)$, worst at $\eta = 1/9$ with saving $Y^{-2/9}$ (right); $1/3 - 131/416 = 0.018429 = 1/54.26$ (right); $K_0T_0 = 1.1447 \times 1.3104 = 1.50001$ and $T_0 = (3/2)^{2/3} = 1.31037$ (right); 217's $f^{\prime} = m\sqrt Y/(k\sqrt n) \approx mY^{1/3}$ and $g^{\prime\prime} \approx (m/2)Y^{1/6}$ at $k = Y^{1/6}$ (right); 216's $955/10^{10/3} = 0.443$ (right).

**C1. The resolved-bound constant.** h177 (PROOF.md item 5) derives $0.36Y^{5/12}X^{-1/4}$ with $\max|F| = 0.59k^{-3/2}$ per bump; the referee (218) finds $\max|F| = 0.42$, which makes the constant $0.26$; 215 and 219 quote $0.36$. Harmless (an upper bound stays an upper bound) but the quoted constant is not the sharp one.

File: `GAP_25DEC.md`
Old:
```
resolved cells $k \le 0.44\gamma^{-1/6}$ obey the Fresnel law with trivial total $0.36Y^{5/12}X^{-1/4} = o(\mu)$ on the whole band;
```
New:
```
resolved cells $k \le 0.44\gamma^{-1/6}$ obey the Fresnel law with trivial total $0.36Y^{5/12}X^{-1/4} = o(\mu)$ on the whole band (with the referee's $\max|F| = 0.42$ in place of $0.59$ the constant is $0.26$, section 218);
```

**C2. (No fix.)** 219's bound at $X = \sqrt Y$: $0.75Y/X^2 = 0.75$, $K_0 = 1.14Y^{1/6}$: $|S| \le 7 + 1.8Y^{1/6} + 3.9$, against $\mu_{\rm block} = 0.48Y^{1/3}$: saving $Y^{-1/6}$ at the top, consistent with "worst $Y^{-2/9}$ at $\eta = 1/9$" since $\eta = 1/6$ gives $Y^{1/6} = Y^{1/3 - 1/6}$, a weaker saving than at $1/9$? Check: $\max(\eta, 1/3 - 2\eta)$ at $\eta = 1/6$ is $1/6$, saving $1/6$; at $\eta = 1/9$ it is $1/9$, saving $2/9$. So the WORST saving on the band is at the top, $Y^{-1/6}$, not $Y^{-2/9}$ at $\eta = 1/9$ ($1/9$ is where the two terms cross, the best point of the $1/3 - 2\eta$ branch). h181's final message says "worst saving $Y^{-2/9}$ at $\eta = 1/9$"; 219 copies it. The right statement: saving $Y^{-\min(1/3 - \eta,\ 2\eta)}$, i.e. $Y^{-2\eta}$ below $\eta = 1/9$ and $Y^{-(1/3 - \eta)}$ above, worst $Y^{-1/6}$ at the top of the band, best $Y^{-2/9}$ at $\eta = 1/9$.

File: `GAP_25DEC.md`
Old (unique, in the 219 header):
```
so $S = o(\mu)$ on the whole band (worst saving $Y^{-2/9}$ at $\eta = 1/9$), replacing Koksma's $2/21$;
```
New:
```
so $S = o(\mu)$ on the whole band with saving $Y^{-\min(2\eta, 1/3 - \eta)}$ (best $Y^{-2/9}$ at $\eta = 1/9$, worst $Y^{-1/6}$ at the top; h181's "worst at $1/9$" has the two words swapped), replacing Koksma's $2/21$;
```

---

## D. Synthesis additions

**D1. WINDOW_PARITY "Added since 47": range and the items 218–220.**

File: `WINDOW_PARITY_25DEC.md`
Old:
```
**Added since 47, the night of 26 Dec** [179–218]:
```
New:
```
**Added since 47, the night of 26 Dec** [179–220]:
```
Old:
```
Theorem N stated as the exact open statement for 48 and shown to lie in the random regime of exponential sums [216, 217].
```
New:
```
Theorem N stated as the exact open statement for 48 and shown to lie in the random regime of exponential sums [216, 217]; the Fresnel decomposition refereed with its local law proved (Voronoi phase $c_0 = \{2\sqrt{YL}\}$), constants corrected and the smooth-cell piece $S$ found missing [218]; Theorem S, $|S| \le 1.0(0.75Y/X^2 + 6) + 1.6K_0 + 3T_0$ at every $Y$, so $S = o(\mu)$ on the whole band and $V - \sum\rho = -C_{\rm tilt} + o(\mu)$ at every $Y$ [219, unrefereed, Lemma E computed]; the night record [220].
```

**D2. Part 13 header time.**

File: `WINDOW_PARITY_25DEC.md`
Old:
```
## 13. Where this leaves the gap goal (score 47 of 50, 05:58 UTC, 26 December 2026)
```
New:
```
## 13. Where this leaves the gap goal (score 47 of 50, 08:30 UTC, 26 December 2026)
```
(Set the time to the moment of application.)

**D3. PLAN line 3: Theorem S.**

File: `PLAN_GAP_25DEC.md`
Old:
```
(section 217: beyond every differencing method),
```
New:
```
(section 217: beyond every differencing method), the smooth-cell piece closed by Theorem S (section 219, unrefereed, one computed lemma), so that $V - \sum\rho = -C_{\rm tilt} + o(\mu)$ at every $Y$ and 48 is Theorem N alone,
```

**D4. THEOREM_K "What Theorem K is not": point to Theorem N as the exact open statement.**

File: `THEOREM_K_26DEC.md`
Old:
```
for which every route pays the $L^1$ factor $K_0$ of Section 7.6.6.
```
New:
```
for which every route pays the $L^1$ factor $K_0$ of Section 7.6.6. In exact form (sections 215–219 of the log): the tilted part splits into Farey cell passages; the resolved passages are Fresnel bumps $\gamma^{-1/2}k^{-3/2}F(kc_0)$ with the Voronoi phase $c_0 = \{2\sqrt{YL}\}$ and are $o(\mu)$ trivially, the smooth-cell piece is $o(\mu)$ by Theorem S (unrefereed), and the whole of the every-$Y$ constant on the top third is Theorem N, the narrow-passage sum $\sum_m\frac1m\sum_k\sum^{\ast}_{j \bmod k}w_{m,k}(j)\,e(2m\sqrt{Y(nk + j)/k}) = o(Y^{1/3})$ at every $Y$, a sum of $\asymp Y^{1/3}$ unit terms whose phase has size $Y^{1/2}$ sampled at $Y^{1/6}$ points, outside the range of every derivative test, differencing, exponent pair and the B-process (section 217).
```

**D5. THEOREM_K open item 4: same pointer.**

File: `THEOREM_K_26DEC.md`
Old:
```
and Huxley's method applied line by line gives only $\eta < 1/54$.
```
New:
```
and Huxley's method applied line by line gives only $\eta < 1/54$. Sharpest form (sections 215–219): Theorem N, the narrow Farey-passage sum with the Voronoi phases $2\sqrt{Y(nk + j)/k}$, $k \le K_0$, is the exact open statement; the resolved passages and the smooth-cell piece (Theorem S, unrefereed) are settled.
```

---

## E. Links and minor

Every `../gap/...` link in sections 209–220 resolves (h172 with `main/p123.py`, `main/p123.json`, `main/band.py`, `main/band.json`; h174, h175 with `meansq.py`, `meansq.jsonl`; h176, h177, h178, h179, h180, h181); the manuscript's links resolve. The GAP header's score line is unchanged (47, last increment section 178) and consistent with the body; it carries no section count. No E findings.

Not in scope, noted: THEOREM_K open item 2 still labels the Davenport–Schinzel piece count "recalled" (as in the fifth and sixth passes); section 220 says "seventh consistency pass over 209–219", this pass covered 209–220.
