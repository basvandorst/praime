# CONSISTENCY6: sixth pass over GAP_25DEC.md sections 199–208, the three synthesis notes and THEOREM_K_26DEC.md

Fork h174, loops 1073–1076, 26 Dec 2026. Scope: sections 199–208 (with 193, 194, 197, 198 re-read for what they changed), WINDOW_PARITY_25DEC.md part 13, LOCATOR_THEOREMS_25DEC.md section 9 (status rows, single-$Y$ paragraphs), PLAN_GAP_25DEC.md line 3, THEOREM_K_26DEC.md (statement, 7.6, status table, open items, addenda). Every old text below was checked to occur exactly once in its file (script in loop 1076). Counts: A 9, B 7, C 1, D 4, E 0 (all links resolve).

Replacement texts are written for a Python `str.replace` with the old text as given (GitHub LaTeX kept; `\prime` forms as in the files).

---

## A. Contradictions (section against section, or section against note)

**A1. LOCATOR, single-$Y$ paragraph item (x): the square-direction obstruction still stated as a fact** (withdrawn in 201).

File: `LOCATOR_THEOREMS_25DEC.md`
Old:
```
the square directions $Y^{1/9} < q, p^{\prime} < Y^{2/9}$, share $0.17\,\mu$, defeat type I, Cauchy–Schwarz and the B-process ([h157](../gap/h157/PROOF.md), section 193).
```
New:
```
the square directions $Y^{1/9} < q, p^{\prime} < Y^{2/9}$, share $0.17\,\mu$, defeat type I, Cauchy–Schwarz and the B-process with the pair $(1/6, 2/3)$ ([h157](../gap/h157/PROOF.md), section 193); withdrawn as an obstruction by the referee ([h163](../gap/h163/REPORT.md), section 201): the higher iterates $A^m(1/2, 1/2)$ are non-trivial for $F < P^{m + 2}$, so $R^{\rm sm} \ll Y^{1/3 - 1/250}$ at every $Y$ with classical pairs, arithmetic remainder $0.010\,\mu$.
```

**A2. LOCATOR, row (V$'_{\rm hyp}$): the bounded-ratio law quoted as the unconditional every-$Y$ statement** (201: vacuous, trivial bound of $Q$ is $2.5\,\mu$).

File: `LOCATOR_THEOREMS_25DEC.md`
Old:
```
unconditionally $V = \mu(1 + O(0.2)) + Q + o(\mu)$ at every $Y$ modulo the response-law model (section 193);
```
New:
```
unconditionally $V - Q = \mu(1 + O(0.011)) + o(\mu)$ at every $Y$ modulo the response-law model (sections 193, 201; the bounded-ratio form $V = \mu(1 + O(0.2)) + Q + o(\mu)$ of 193 says nothing about $V$, since the trivial bound of $Q$ is $2.5\,\mu$);
```

**A3. WINDOW_PARITY, paragraph "The every-prime statement", last sentence: $R$ "needs a power saving over the square box" and $Q$ "needs a moment bound of order six or eight"** (201 settles $R$; 204 shows the moment route circular; 204–205 refine to $M$ and $C$).

File: `WINDOW_PARITY_25DEC.md`
Old:
```
After the split $V - \mu = R + Q$ [175, 185] the requirement reads: $R$ is a short Voronoi sum with smooth bilinear weights (plus an arithmetic remainder of at most $0.045\,\mu$) and needs a power saving over the square box of directions [188, 193]; $Q$ is incoherent with $\mathrm{Var}\,Q = 0.0255\,T^2\ell$ and needs a moment bound of order six (logs) or eight (margin) [185]; a block of $Y$ shorter than $z^2$ is the single-$Y$ statement, since no residue $Y \bmod x^2$ wraps [192].
```
New:
```
After the split $V - \mu = R + Q$ [175, 185] the requirement read: $R$ is a short Voronoi sum with smooth bilinear weights (plus an arithmetic remainder of at most $0.045\,\mu$) and needs a power saving [188, 193], now done at every $Y$ by higher exponent-pair iterates with the remainder reduced to $0.010\,\mu$ [201]; $Q$ is incoherent with $\mathrm{Var}\,Q = 0.0255\,T^2\ell$ [185], and its moment route (order six or eight) is circular, one bad $Y$ inflating the dyadic sixth moment by $150\ell^3$ [204]; the working split is now by the $r^{\prime} = 0$ Fourier line, $V - \mu = (M - \mathbb EM) + (C - \mathbb EC)$, with $M$ settled at every $Y$ by Huxley's theorem and the tilted part $C$ open [204, 205]; a block of $Y$ shorter than $z^2$ is the single-$Y$ statement, since no residue $Y \bmod x^2$ wraps [192].
```

**A4. WINDOW_PARITY, "What 47 means": "48 unconditional is equivalent in strength to progress on the exponent pair conjecture for the top 8 %"** contradicts 197/200/206 (even the conjecture reaches only $Y^{4/9}$; the top third is out of reach of every pair; the obstruction is the $L^1$ factor $K_0$). The sentence also contradicts its own second half.

File: `WINDOW_PARITY_25DEC.md`
Old:
```
So 48 unconditional is equivalent in strength to progress on the exponent pair conjecture for the top $8$ % of the band in log measure; 48 conditional on that conjecture is a statement we can write for $X \le Y^{4/9 - \varepsilon}$, two thirds of the band in log measure, without a point; the top third needs a route that does not pay the Farey $L^1$ factor [197].
```
New:
```
So 48 unconditional needs more than exponent-pair progress: even the exponent pair conjecture reaches only $X \le Y^{4/9 - \varepsilon}$, two thirds of the band in log measure, where 48 conditional on it is a statement we can write without a point; the top third needs a bound that does not pay the $L^1$ factor $K_0$ of the minimiser cells of $\{Y/x^2\}$, the single obstruction behind every route we have, stated as a Fourier box, as Farey intervals and as Bohr sets [197, 200, 206].
```

**A5. PLAN line 3: the same contradiction** ("48 unconditional is equivalent in strength to progress on the exponent pair conjecture" next to "for $X \le Y^{4/9 - \varepsilon}$ only").

File: `PLAN_GAP_25DEC.md`
Old:
```
so 48 unconditional is equivalent in strength to progress on the exponent pair conjecture, and 48 conditional on it is writable without a point for $X \le Y^{4/9 - \varepsilon}$ only (the Farey route's ceiling, sections 197 and 200, refereed; the top third of the band stays open even conditionally);
```
New:
```
so 48 conditional on the exponent pair conjecture is writable without a point for $X \le Y^{4/9 - \varepsilon}$ only (the Farey route's ceiling, sections 197 and 200, refereed), and 48 on the top third, conditional or not, needs a bound that does not pay the $L^1$ factor $K_0$ of the minimiser cells of $\{Y/x^2\}$, the single obstruction behind every route (section 206);
```

**A6. LOCATOR, paragraph "The pointwise constant at a single $Y$", last clause: "equivalent in strength to an exponent pair beyond Huxley's and Bourgain's for the top 8 %"** (same contradiction with 197/206).

File: `LOCATOR_THEOREMS_25DEC.md`
Old:
```
and the exact constant on the top third of the band is equivalent in strength to an exponent pair beyond Huxley's and Bourgain's for the top $8$ % of the band in log measure.
```
New:
```
and the exact constant on the top third of the band, $x > Y^{4/9}$, is out of reach of every exponent pair, the conjectural one included, on every route we have: the $L^1$ factor $K_0$ of the minimiser cells of $\{Y/x^2\}$ is the single obstruction (sections 197, 200, 206); there the marginal part is settled by Huxley's theorem and the tilted part $C$ is open (sections 204, 205).
```

**A7. GAP section 201, closing sentence: "48 is now exactly $Q = o(\mu)$ at every $Y$"**, refined by 204–205 (log convention: add a pointer, as in 190 and 193).

File: `GAP_25DEC.md`
Old:
```
so 48 is now exactly: $Q = o(\mu)$ at every $Y$. Score **47**.
```
New:
```
so 48 is now exactly: $Q = o(\mu)$ at every $Y$ (refined in sections 204–205: the marginal part of the fluctuation is settled by Huxley's theorem, and 48 is the tilted part $C - \mathbb EC = o(\mu)$ at every $Y$ on the top third). Score **47**.
```

**A8. GAP section 204 header still labels the marginal-part argument "unrefereed"** (refereed in 205).

File: `GAP_25DEC.md`
Old:
```
(derived, unrefereed; plain exponent pairs fail)
```
New:
```
(derived; refereed in section 205; plain exponent pairs fail)
```

**A9. WINDOW_PARITY, open item 2: "the every-$Y$ law is K$_8$ [176]"** without the circularity of 204 and the $M/C$ refinement.

File: `WINDOW_PARITY_25DEC.md`
Old:
```
what remains at a single $Y$ is the shift-coupled residual $Q$ [175], for which the every-$Y$ law is K$_8$ [176]; on the bottom of the band the constant is a theorem (Theorem K [178]).
```
New:
```
what remains at a single $Y$ is the shift-coupled residual $Q$ [175]; its moment route (K$_6$ with logarithms, K$_8$ with margin [176]) is circular, one bad $Y$ inflating the dyadic sixth moment by $150\ell^3$ [204]; after the split by the $r^{\prime} = 0$ line the marginal part is settled at every $Y$ and the tilted part $C$ is the open statement [204, 205]; on the bottom of the band the constant is a theorem (Theorem K [178], range $1/27$ by the Farey route [200, 207]).
```

---

## B. Stale labels

**B1. GAP 203 header and body: doubled qualifier** from the blanket replacement of 203 ("$4.6q + 4$ ($q \ge 2$) holds for $q \ge 2$").

File: `GAP_25DEC.md`
Old:
```
the constant $4.6q + 4$ ($q \ge 2$) holds for $q \ge 2$ only, uniform form
```
New:
```
the constant $4.6q + 4$ holds for $q \ge 2$ only, uniform form
```
Old:
```
(4) The constant $4.6q + 4$ ($q \ge 2$) holds for $q \ge 2$ (fails
```
New:
```
(4) The constant $4.6q + 4$ holds for $q \ge 2$ (fails
```

**B2. GAP 198 body: the restated Theorem Q formula carries no $q \ge 2$** (the header does).

File: `GAP_25DEC.md`
Old:
```
\ge Y^{1/3}/(4.6q + 4)$ (section 194 had
```
New:
```
\ge Y^{1/3}/(4.6q + 4)$ for $q \ge 2$ (at $q = 1$ the bound is $9$, not $8.6$; uniform form $4.6q + 5$, section 203) (section 194 had
```

**B3. LOCATOR, Floor row: Lemma Q's exact threshold "section 198, unrefereed"** (refereed 203), formula without $q \ge 2$.

File: `LOCATOR_THEOREMS_25DEC.md`
Old:
```
sharpened to $Y^{1/3}/(4.6q + 4)$ by the exact threshold $W^{\ast} = \lceil(g + 1)/2 + \delta\rceil$ of Lemma Q (section 198, unrefereed; quadratic in $q$, so no $\sqrt q$ constant)
```
New:
```
sharpened to $Y^{1/3}/(4.6q + 4)$ for $q \ge 2$ by the exact threshold $W^{\ast} = \lceil(g + 1)/2 + \delta\rceil$ of Lemma Q (section 198, refereed [h167](../gap/h167/REPORT.md), section 203; quadratic in $q$, so no $\sqrt q$ constant; middle coefficients non-zero to $q = 60$)
```

**B4. WINDOW_PARITY, open item 6 and the "Added since 47" paragraph: "[198, unrefereed]" twice** (refereed 203).

File: `WINDOW_PARITY_25DEC.md`
Old:
```
the exact threshold of Lemma Q gives $4.6q + 4$ ($q \ge 2$) and refutes the $\sqrt q$ hope [198, unrefereed]
```
New:
```
the exact threshold of Lemma Q gives $4.6q + 4$ ($q \ge 2$) and refutes the $\sqrt q$ hope [198, refereed 203]
```
(The second occurrence, at the end of the "Added since 47" paragraph, is replaced in D1 below.)

**B5. GAP 200 header: "the written form of one $L^2$ step"** (written out in 207; header is a record, add the pointer).

File: `GAP_25DEC.md`
Old:
```
modulo the pair $(1/6, 2/3)$, Vaaler's construction and the written form of one $L^2$ step;
```
New:
```
modulo the pair $(1/6, 2/3)$, Vaaler's construction and the written form of one $L^2$ step (written out as Lemma L, section 207);
```

**B6. THEOREM_K open item 1: "The extended range $1/51$ is the refereed range"** (the current refereed range is $1/27$).

File: `THEOREM_K_26DEC.md`
Old:
```
The extended range $1/51$ is the refereed range; the two-range statement stands only as a record.
```
New:
```
The extended range $1/51$ was the refereed range of the discrepancy route; since the Farey route (Section 7.6, refereed h164, Lemma L h169) the current range is $1/27$, and the two discrepancy ranges stand as a record and as the better saving for $\eta < 1/387$.
```

**B7. LOCATOR, Theorem K row header leads with $1/51$.** (Also THEOREM_K Section 0 headline label omits Vaaler for the Farey range; the bullet has it.)

File: `LOCATOR_THEOREMS_25DEC.md`
Old:
```
Theorem K, exact constant at EVERY $Y$ on the bottom of the band $x \le Y^{1/3 + 1/51}$ (all inputs refereed, section 181; $1/27$ by the Farey route, sections 197 and 200, refereed)
```
New:
```
Theorem K, exact constant at EVERY $Y$ on the bottom of the band $x \le Y^{1/3 + 1/27}$ (Farey route, refereed, sections 197, 200, 207; $1/51$ by the discrepancy route, all inputs refereed, section 181)
```
File: `THEOREM_K_26DEC.md`
Old:
```
**Theorem K (block law at every integer $Y$; proved modulo the exponent pair $(1/6, 2/3)$, and in the first two ranges also modulo the vertex law in its affine-invariant form).**
```
New:
```
**Theorem K (block law at every integer $Y$; proved modulo the exponent pair $(1/6, 2/3)$; in the first two ranges also modulo the vertex law in its affine-invariant form, in the Farey range also modulo Vaaler's construction).**
```

---

## C. Arithmetic

All items of the brief agree: $131/416 = 0.314904$, $1/3 - 131/416 = 0.018429 = 1/54.26$ ("$\approx 1/54$" in 206 is right); $23/73 = 0.315068$; $(1 - k - l)/(3(1 - k + l))$: $(1/6, 2/3) \to 1/27$, $(13/84, 55/84) \to 8/189$, $(0, 1/2) \to 1/9$ (exact fractions); shares $6\eta$: $22.2$ %, $25.4$ %, $66.7$ %; $K_0T_0 = 1.1447 \times 1.3104 = 1.50001$; $T_0 - c' = 0.6179$ (200 and 202 give $0.617815$–$0.617831$, consistent); $0.02151/0.6925 = 0.03106$; Lemma L constant: $\sqrt{80N^2K_0 \cdot 0.02151\gamma^{1/3}}$ with $N = 1/(\varepsilon\rho)$, $K_0\gamma^{1/3} = 1.1447$, $\rho = 0.69254\gamma^{1/3}$ gives $1.7704\,K_0/\varepsilon$ ("$1.77$" right); the crossing of the two routes, $1/42 - 17\eta/14 = 1/45 - 3\eta/5$, gives $\eta = 70/(630 \cdot 43) = 1/387$ (right); 206's crossover $1/9 + x/2 = 131/416$ gives $x = 0.4076$ and $K_0 = Y^{0.0743}$ (right); 203's $W^{\ast} = \lfloor\Phi(q)/2\rfloor + 1$ values $6, 17, 65, 140, 246, 388, 552$ match $\Phi(q) = 10, 32, 128, 278, 490, 774, 1102$ at $q = 5, 10, 20, 30, 40, 50, 60$; 200's $1/T_0 = 76.3, 354.2$ match $\gamma = 10^{-6}, 10^{-8}$. The $K_6$ reduction of 204 (iv) checks: count $= Y_0K_6(C_QT^2\ell)^3/(\varepsilon c'T^2\ell)^6 = K_6(C_Q/c'^2)^3\varepsilon^{-6}\ell^{-3}$ with $Y_0 = T^6$, and one bad $Y$ contributes $\mu^6/Y_0 = 0.108\,T^6\ell^6$ against $15(C_QT^2\ell)^3$, ratio $150\ell^3$ (right).

**C1. GAP 204 (iv): the constant $0.23$ does not match the threshold $0.42/\sqrt\ell$.** h168 uses $C_Q = 0.036$ (the full residual $Q_{\rm full}$ of h150, finite-band offset included), which gives $(C_Q/c'^2)^{1/2} = 0.274$ and, with $K_6 = 14$, the threshold $0.42/\sqrt\ell$; the section's $0.23 = \sqrt{0.0255}/c'$ belongs to $\mathrm{Var}\,Q = 0.0255\,T^2\ell$ and would give $0.35/\sqrt\ell$.

File: `GAP_25DEC.md`
Old:
```
the exceptional count in a dyadic block is $\le K_6(0.23/\varepsilon)^6\ell^{-3}$
```
New:
```
the exceptional count in a dyadic block is $\le K_6(0.27/\varepsilon)^6\ell^{-3}$ (with $\mathrm{Var}\,Q_{\rm full} = 0.036\,T^2\ell$, h150's full residual including the finite-band offset, as h168 uses; with $0.0255$ the constant is $0.23$ and the threshold below $0.35/\sqrt\ell$)
```

---

## D. Synthesis additions

**D1. WINDOW_PARITY "Added since 47": range and the eight items of 199–208.**

File: `WINDOW_PARITY_25DEC.md`
Old:
```
**Added since 47, the night of 26 Dec** [179–198]:
```
New:
```
**Added since 47, the night of 26 Dec** [179–208]:
```
Old:
```
Lemma Q made exact, constant $4.6q + 4$ ($q \ge 2$) [198, unrefereed].
```
New:
```
Lemma Q made exact, constant $4.6q + 4$ ($q \ge 2$) [198, refereed 203: criterion, corollaries and the $q \ge 2$ qualifier hold, middle coefficients non-zero to $q = 60$]; the fifth consistency pass [199]; the Farey route refereed, depth lemma proved, Theorem K at $1/27$ [200]; Theorem R$^{\prime}$ refereed and the square-direction obstruction withdrawn: higher exponent-pair iterates give $R^{\rm sm} \ll Y^{1/3 - 1/250}$ at every $Y$, arithmetic remainder $0.010\,\mu$, the bounded-ratio law vacuous [201]; the Theorem K manuscript revised with the Farey route and Lemma L, the two routes crossing at $\eta = 1/387$ [202, 208]; the split $V - \mu = (M - \mathbb EM) + (C - \mathbb EC)$ by the $r^{\prime} = 0$ line, the marginal part $M$ (a weighted band-divisor count of $[Y, Y + 1.31Y^{1/3}]$) settled at every $Y$ by Huxley's $131/416$ (refereed), $\mathrm{corr}(M, C) = -0.955$ with $\mathrm{Var}\,C \approx 4\,\mathrm{Var}\,V$, the $K_6$ route circular [204, 205]; the three-term form $L_x = (1 - a) + \psi(Y/x) - \psi(Y/x - a)$ and Huxley's method line by line on $C$ (range $1/54$, weaker than Farey), the single obstruction named: the $L^1$ factor $K_0$ of the minimiser cells of $\{Y/x^2\}$ [206]; Lemma L, the $L^2$ step of the Farey route written out, so Theorem K's Farey range rests on the pair and Vaaler alone [207].
```

**D2. WINDOW_PARITY part 13 header time.**

File: `WINDOW_PARITY_25DEC.md`
Old:
```
## 13. Where this leaves the gap goal (score 47 of 50, 04:36 UTC, 26 December 2026)
```
New:
```
## 13. Where this leaves the gap goal (score 47 of 50, 05:15 UTC, 26 December 2026)
```

**D3. THEOREM_K "What Theorem K is not": the complementary tool is no longer only the depth channel.**

File: `THEOREM_K_26DEC.md`
Old:
```
The constant at every $Y$ on the whole band, hence at every prime, remains open; the complementary tool there is the depth channel (Theorem H, sections 159, 162, 168 of the log), see Section 10.
```
New:
```
The constant at every $Y$ on the whole band, hence at every prime, remains open; the complementary tool there was the depth channel (Theorem H, sections 159, 162, 168 of the log), see Section 10. Since then (sections 201, 204–206 of the log) the coherent part of the fluctuation is $o(\mu)$ at every $Y$ by classical exponent pairs, its marginal part (the $r' = 0$ Fourier line, a weighted band-divisor count of $[Y, Y + 1.31Y^{1/3}]$) is $\ll Y^{131/416 + \varepsilon}$ at every $Y$ by Huxley's lattice-point theorem, and what is open on the top third is the tilted part $\sum_x\Psi(Y/x, Y/x^2)$, for which every route pays the $L^1$ factor $K_0$ of Section 7.6.6.
```

**D4. THEOREM_K open item 4: update after 201 and 204–206.**

File: `THEOREM_K_26DEC.md`
Old:
```
the top third by neither route. See the single-$Y$ paragraph of `LOCATOR_THEOREMS_25DEC.md`, Section 9.
```
New:
```
the top third by neither route. See the single-$Y$ paragraph of `LOCATOR_THEOREMS_25DEC.md`, Section 9. Update (sections 201, 204–206 of the log): the coherent part is settled at every $Y$ by higher exponent-pair iterates, the marginal part by Huxley's $131/416$; the tilted part on the top third is the open statement, in three equivalent forms (Fourier box, Farey intervals, Bohr sets of the minimiser cells of $\{Y/x^2\}$), and Huxley's method applied line by line gives only $\eta < 1/54$.
```

---

## E. Links and minor

Every `../gap/...` link in sections 199–208 resolves (h163, h164, h165, h166, h167, h168, h169, h170, h171, h173) and `THEOREM_K_26DEC.md` resolves; every `../gap/...` link in THEOREM_K_26DEC.md resolves. Loop numbers 1025–1072 are accounted for without overlap (1065–1070 belong to h172, still running, not yet in the log). No E findings.

Not in scope, noted: THEOREM_K status rows "Piece count $P \ll R^{4/3}$ ... (h139), unrefereed" and line 211 keep "unrefereed" for the Davenport–Schinzel step; whether h147 covered it was not checked here (the fifth pass left it open too).
