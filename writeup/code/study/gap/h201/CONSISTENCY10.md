# CONSISTENCY10 (h201, loops 1239–1242): sections 236–241, both manuscripts, the paper, the synthesis notes

Scope: GAP_25DEC.md 236–241 (with 228, 238), THEOREM_K_26DEC.md Sections 1–3 and status table, THEOREM_N_26DEC.md Sections 0, 5, 6 and tables, PAPER_HULL_26DEC.md whole, WINDOW_PARITY part 13, LOCATOR section 9, PLAN line 3, gap/h195/OUTLINE.md. Each Old is verbatim and was checked to occur exactly once in its file at 10:40 UTC. Applier format as CONSISTENCY5–9 (File / Old / New).

Summary of the state found: the h200 corrections (threshold $2.2\cdot10^5$, $\gamma \ge 1/2$ remark, band-end remark) ARE applied in THEOREM_K Section 3 and PAPER Lemma 2.3. What remains stale is every sentence that still lists the divisor-tie statement (Section 3.5 / section 228) as an INPUT, the two "proved modulo the exponent pair" labels of the exceptional set, the THEOREM_K status row, and the synthesis pointers.

## A. Stale "modulo the divisor-tie statement" / exceptional-set remnants

**A1.** File: `GAP_25DEC.md`
Old:
```
(loops 1219–1224, hand-off, 10:18 UTC). Score **47** (awarded at the discrepancy range, which stands).
```
New:
```
(loops 1219–1224, hand-off, 10:18 UTC). Score **47** (awarded at the discrepancy range, which stands). *Superseded by 240–241: Lemma E1 (proved, refereed) bounds the exceptional set by $2.41XY^{-1/3}(d(Y-1)+d(Y)+d(Y+1))$ on every block, so Theorem K holds modulo the pair and Vaaler on the whole Farey range and Theorem R needs no divisor-tie input.*
```

**A2.** File: `GAP_25DEC.md`
Old:
```
Unrefereed as a paper. Score **47**.
```
New:
```
Refereed as a paper by h198 (238, $28$ edits applied); the one real gap found there (A1, the exceptional set) is closed by Lemma 2.3 = Lemma E1 (240–241). Score **47**.
```

**A3.** File: `PAPER_HULL_26DEC.md`
Old:
```
**Lemma 2.2 (parametrisation; proved, exceptional set proved modulo the exponent pair).** For $|k| \le W$,
```
New:
```
**Lemma 2.2 (parametrisation; proved, exceptional set bounded by Lemma 2.3, proved).** For $|k| \le W$,
```

**A4.** File: `PAPER_HULL_26DEC.md`
Old:
```
Then (Theorem 3.2 below), up to a negligible exceptional set,
```
New:
```
Then (Theorem 3.2 below), outside the divisor set of Lemma 2.3 (at most $2.41\,XN^{-1/3}(d(N-1) + d(N) + d(N+1))$ values of $x$ per block),
```

**A5.** File: `PAPER_HULL_26DEC.md`
Old:
```
The proof uses two recalled inputs: the exponent pair $(1/6, 2/3)$ with its derivative conditions, and Vaaler's majorant and minorant; for $\eta \ge 0.019$ it also uses the divisor-tie description of the exceptional set (Section 3.5, derived), see Lemma 2.2.
```
New:
```
The proof uses two recalled inputs: the exponent pair $(1/6, 2/3)$ with its derivative conditions, and Vaaler's majorant and minorant. The exceptional set of the local model costs nothing: it is a divisor set (Lemma 2.3, proved), of relative size $N^{-(1/3 - \eta) + \varepsilon}$.
```

**A6.** File: `PAPER_HULL_26DEC.md`
Old:
```
The error bound uses Huxley's lattice-point theorem (2003; the exponent $131/416$), the divisor-tie description of the exceptional set (Section 3.5, derived), and, on the top block only, a computed lemma on the running mean of the Farey envelope (Lemma E, Section 6.4).
```
New:
```
The error bound uses Huxley's lattice-point theorem (2003; the exponent $131/416$) and, on the top block only, a computed lemma on the running mean of the Farey envelope (Lemma E, Section 6.4); the exceptional set of the local model is the divisor set of Lemma 2.3 (proved), below $N^{\eta + \varepsilon}$ on every block.
```

**A7.** File: `PAPER_HULL_26DEC.md`
Old:
```
adding the divisor ties of Section 3.5 (derived), which replace the exceptional set of Lemma 2.2 on these blocks, gives
```
New:
```
adding the exceptional set of Lemma 2.3 ($\le 2.41\,XN^{-1/3}(d(N-1) + d(N) + d(N+1)) \ll N^{\eta + \varepsilon}$, proved) and the band-end effect ($\le 1.15N^{1/6} + 4$) gives
```

**A8.** File: `PAPER_HULL_26DEC.md`
Old:
```
+ 0.06\,N^{1/2}X^{-1/2} + d(N),$$
```
New:
```
+ 0.06\,N^{1/2}X^{-1/2} + 2.41\,XN^{-1/3}\bigl(d(N-1) + d(N) + d(N+1)\bigr) + 1.15N^{1/6} + 4,$$
```

**A9.** File: `PAPER_HULL_26DEC.md`
Old:
```
This proves Theorem R, modulo Huxley's theorem, Section 3.5 and, on the top block, Lemma E. $\square$
```
New:
```
This proves Theorem R, modulo Huxley's theorem and, on the top block, Lemma E; the exceptional set enters through Lemma 2.3 (proved). $\square$
```

## B. Status tables and labels

**B1.** File: `THEOREM_K_26DEC.md`
Old:
```
| proved; exceptional set $\ll X^3/Y + WNY^{-\delta}$, relative $Y^{5\eta/2 - \delta}$, proved modulo the pair (h142 fixed the exponent); mismatch $\le 4\cdot10^{-3}$ per $x$ in exact arithmetic |
```
New:
```
| proved; exceptional set $\le 2.41\,XY^{-1/3}(d(Y-1) + d(Y) + d(Y+1))$ per block, relative $Y^{-(1/3 - \eta) + \varepsilon}$ (Lemma E1, [h199](../gap/h199/PROOF.md), refereed [h200](../gap/h200/REPORT.md); replaces the discrepancy bound $\ll X^3/Y + WNY^{-\delta}$, which h198 showed insufficient for $\eta \ge 0.019$); mismatch $\le 4\cdot10^{-3}$ per $x$ in exact arithmetic |
| Lemma E1 (a mismatch $L_x \ne \Phi_x$ forces $(x-k) \mid Y$, $(x-k) \mid (Y-1)$ or $(x+k) \mid (Y+1)$ for some $k \le 1.2006\gamma^{-1/3}$; hypotheses $Y \ge 2.2\cdot10^5$, window inside the band) | proved (h199), refereed h200 with own code: $277/277$ and $229/230$ mismatches explained (the one left is the band end); band ends change $\le 1.15Y^{1/6} + 4$ values |
```

**B2.** File: `THEOREM_K_26DEC.md`
Old:
```
exceptional set as corrected in [h134](../gap/h134/REPORT.md), item 1, and [h142](../gap/h142/REPORT.md), item 4). For $\lvert k\rvert \le W$,
```
New:
```
exceptional set as corrected in [h134](../gap/h134/REPORT.md), item 1, and [h142](../gap/h142/REPORT.md), item 4, and bounded by Lemma E1 below). For $\lvert k\rvert \le W$,
```

**B3.** File: `THEOREM_N_26DEC.md` (status table: add the exceptional set as a proved input; Old is the Theorem R row)
Old:
```
| **Theorem R** | proved modulo Huxley and, on the top block only ($\eta$ near $1/6$), Lemma E; elsewhere the unconditional Theorem S suffices (h182); the narrow sum defined exactly |
```
New:
```
| Exceptional set of the local model: $\le 2.41\,XY^{-1/3}(d(Y-1) + d(Y) + d(Y+1))$ per block | proved (Lemma E1, [h199](../gap/h199/PROOF.md)), refereed [h200](../gap/h200/REPORT.md); no divisor-tie input |
| **Theorem R** | proved modulo Huxley and, on the top block only ($\eta$ near $1/6$), Lemma E; elsewhere the unconditional Theorem S suffices (h182); the narrow sum defined exactly; the exceptional set by Lemma E1 |
```

## C. Paper: Section 3.5 as a remark, OUTLINE

**C1.** File: `PAPER_HULL_26DEC.md`
Old:
```
### 3.5 Divisor ties
```
New:
```
### 3.5 Remark: the fine structure of the exceptional set
```

**C2.** File: `PAPER_HULL_26DEC.md`
Old:
```
below every error term of Theorems K and R. (Derived; checked at $N$ near $10^9$ in eight structured families.)
```
New:
```
below every error term of Theorems K and R. (Derived; checked at $N$ near $10^9$ in eight structured families and at seven $N$ up to $2\cdot10^{11}$.) This remark describes which elements of the divisor set of Lemma 2.3 are actual mismatches; the proofs use only Lemma 2.3.
```

**C3.** File: `OUTLINE.md` (gap/h195)
Old:
```
Lemma A (edge length), Lemma 1 (parametrisation, exceptional set), $\Phi$ on the torus | K §1–3 |
```
New:
```
Lemma A (edge length), Lemma 1 (parametrisation), Lemma E1 = paper Lemma 2.3 (the exceptional set is a divisor set; proved h199, refereed h200), $\Phi$ on the torus | K §1–3; log 240–241 |
```

**C4.** File: `OUTLINE.md` (gap/h195)
Old:
```
the density integral $\rho(\gamma)$ and the constant $c'$, divisor ties | K §4–5; log 228 |
```
New:
```
the density integral $\rho(\gamma)$ and the constant $c'$, divisor ties as a remark on fine structure | K §4–5; log 228, 240 |
```

Note on OUTLINE: h198 asked for an added item list (A1 first item a referee will raise; Huxley statement check C5; literature search C2; companion reference for the almost-every law). The list was never added; A1 is now closed, the other three stand as open editorial items. Recommended append (no Old, append at end of OUTLINE.md): "Open editorial items (h198, 26 Dec): the exact statement of Huxley 2003 used in Section 5 to be checked against the paper; a literature search for the closed form of the vertex condition and the $c'$ integral; the companion reference for the almost-every law. Closed: the exceptional set (Lemma 2.3, h199/h200)."

Cross-references in Lemma 2.3 checked: Lemma 2.1 exists and states $R \ge 2.1x^{3/2}/\sqrt N + 1$, $x \ge 8$ (matches $R_{\rm loc}$); Theorem 3.2 is the exact formula with $m_W$ (the necessity and sufficiency halves used in (a), (b)); Lemma 3.4 is Lemma D for $\gamma \in (0, 1/2)$ with $K_0 = (3/2)^{1/3}\gamma^{-1/3}$, $T_0 = 1.3104\gamma^{1/3}$ (the $\gamma \ge 1/2$ remark in (b) is therefore needed and present). All three numbers are correct.

## D. Synthesis notes

**D1.** File: `WINDOW_PARITY_25DEC.md`
Old:
```
[179–235]:
```
New:
```
[179–241]:
```

**D2.** File: `WINDOW_PARITY_25DEC.md`
Old:
```
withdrawn [232–234, refereed 235].
```
New:
```
withdrawn [232–234, refereed 235]; the rank-two program is closed in that frame; a paper draft on the hull (Theorems K, R, N; no primes, no locator) written and refereed [236, 238]; three other paths to 48 examined and none defensible: the band cannot be mirrored (the locator needs $D(Y) \bmod 4$), no coefficient-free hypothesis implies the narrow sum, a per-$Y$ walk is not a theorem; the vertex law holds on the top third alone within $4$ % [237]; the function-field analogue is degenerate at the top of the band and loses the same $K_0$-type factor [239]; the paper referee found that the exceptional set of the local model had never been bounded on the Farey range, and Lemma E1 closed it: a mismatch forces a divisor of $Y - 1$, $Y$ or $Y + 1$ within $1.2\gamma^{-1/3}$ of $x$, so the set is $\le 2.41XY^{-1/3}(d(Y-1) + d(Y) + d(Y+1))$ per block, proved with no exponent pair, refereed with own code [240, 241].
```

**D3.** File: `LOCATOR_THEOREMS_25DEC.md`
Old:
```
up to a Taylor exceptional set;
```
New:
```
up to a Taylor exceptional set, which is a divisor set of size $\le 2.41XY^{-1/3}(d(Y-1) + d(Y) + d(Y+1))$ per block (Lemma E1, proved, refereed; sections 240–241);
```

**D4.** File: `PLAN_GAP_25DEC.md`
Old:
```
sections 1–235
```
New:
```
sections 1–241
```

**D5 (optional markers).** File: `GAP_25DEC.md`
Old:
```
(main session, derived, unrefereed): Bourgain–Watt
```
New:
```
(main session, derived; refereed 235 with one typo fixed): Bourgain–Watt
```
File: `GAP_25DEC.md`
Old:
```
(main session, derived and heuristic, unrefereed)
```
New:
```
(main session, derived and heuristic; withdrawn in 234, refereed 235)
```

## E. Arithmetic (all checked, no edit)

- $K_1 = 1.2006\gamma^{-1/3}$: $(10/11)K_1^2\gamma = T_0 = (3/2)^{2/3}\gamma^{1/3}$ gives $K_1^2 = 1.1\cdot1.31037 = 1.44141$, $K_1 = 1.20059$; $(3/2)^{2/3} = e^{(2/3)\ln1.5} = e^{0.270310} = 1.31037$. ✓
- $K_1^3\gamma = 1.2006^3 = 1.7306 < 2$. ✓ ($K_0 = 1.1447 < K_1$.)
- $K_1(2X) = 1.2006\,(Y/(8X^3))^{-1/3} = 1.2006\cdot2X\,Y^{-1/3} = 2.4012\,XY^{-1/3}$. ✓
- Relative size: $|E_X| \ll XY^{-1/3}Y^{\varepsilon} = Y^{\eta + \varepsilon}$ against the block mean $c'\ln2\cdot Y^{1/3} = 0.48Y^{1/3}$: ratio $Y^{\eta - 1/3 + \varepsilon}$, and $1/3 - \eta \ge 1/6$ on the band; $1/6 > 1/45 \ge \delta'$, $> 0.0184$. ✓
- Threshold: $R_{\rm loc} \le x/10$ at $x = \sqrt Y$ needs $2.1Y^{1/4} + 1 \le \sqrt Y/10$; with $Y^{1/4} = u$: $u^2 - 21u - 10 \ge 0$, $u \ge 21.47$, $Y \ge 2.12\cdot10^5$; "$2.2\cdot10^5$" is a valid (slightly stronger) statement. The old "$10^4$" fails ($u = 10$). ✓
- Band-end bound $1.15Y^{1/6} + 4$: $K_0$ at $x = \sqrt Y$ is $1.1447\,(Y^{-1/2})^{-1/3} = 1.1447Y^{1/6}$; "$1.15$" rounds up. ✓
- 237: $0.0757/(1/6) = 45.4$ %, $0.0439\cdot6 = 26.3$ %, $Y^{4/9}$ ceiling: $1/3 + 1/9 = 4/9$. ✓ 239: $E|S_1|^2 = q^d$ is Parseval over the $q^d$ monic $x$ with the uniform character average. ✓
- 241: "$229/230$ explained, the one left is the end point $x = A$" is consistent with Lemma E1's hypothesis (window inside the band) and with the band-end remark. ✓

## F. Links (all resolve)

`../gap/h195/OUTLINE.md`, `../gap/h196/NOTE.md`, `sweep.py`, `sweep2.py`, `tilt.py`, `../gap/h197/NOTE.md`, `tophull.py`, `tophull.json`, `../gap/h198/REVIEW.md`, `../gap/h199/PROOF.md`, `excset.py`, `../gap/h200/REPORT.md`, `ref_excset.py`, `PAPER_HULL_26DEC.md`: present.

## Remaining "unrefereed" labels in the four notes and their current justification

| place | statement | justification now |
|---|---|---|
| THEOREM_K line 5, 191, 209, status row "Piece count $P \ll R^{4/3}\alpha$", open item 2 | $P \ll R^{4/3 + o(1)}$ via Davenport–Schinzel (h139) | still unrefereed; not an input of the Farey route (only of Bound B of the discrepancy route, whose range $1/51$ is also reached by Bound A with Lemma D); correctly labelled |
| THEOREM_K Addendum 1 (line 375) | "remaining unrefereed labels refer to h129, h135, h138 steps that ..." | meta-sentence, accurate |
| THEOREM_N status row (line 198) | narrow-sum exact Fourier form, $E_q = O(\lvert I\rvert\gamma^{1/6}) + O(1)$ per passage (h180) | unrefereed; enters Theorem N's statement only (open), not Theorem R; correctly labelled |
| LOCATOR line 177 | "sections 232–234 unrefereed as written, refereed with four numbers corrected in 235" | accurate |
| GAP 232, 233 headers | "unrefereed" in the headers | superseded by 235; optional markers D5 |
| PAPER | none | — |

No remaining "unrefereed" label covers an input of Theorem K (Farey range) or Theorem R.
