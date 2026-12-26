# Consistency pass 5 (fork h165, loops 1035–1038, 04:33 UTC, 26 Dec 2026)

Scope: GAP_25DEC.md sections 184–198; WINDOW_PARITY_25DEC.md part 13; PLAN_GAP_25DEC.md line 3; LOCATOR_THEOREMS_25DEC.md sections 7–9; THEOREM_K_26DEC.md. Read in full, links and arithmetic recomputed. Nothing was edited under the repo.

Counts: **A (contradictions between notes) 2; B (stale status, superseded statements) 4; C (minor, markers, times, missing loop records) 5; D (checked, agree) 9.** All replacement texts below are verbatim and occur once in the named file (checked with grep).

Caution on A1/A2 and B2: section 197 (Farey route, range 1/27, ceiling $Y^{4/9}$) is *unrefereed*, referee h164 running. Apply the replacements that cite 197 only with the label "unrefereed, referee h164" or after h164 reports; the stale-"unrefereed" fixes of B1 (h139/Lemma D) are independent of h164 and can be applied at once.

---

## A. Contradictions between notes

### A1. "The conjectural pair gives the whole band" (WINDOW_PARITY part 13, line 241) contradicts section 197

Section 193 (direction view, $\alpha$-line alone) says: van der Corput $X < Y^{4/9}$, Huxley/Bourgain $X < Y^{0.46}$, conjectural pair the whole band. Section 197 (full bookkeeping with the intrinsic $L^1$ factor $K_0$) says the conjectural pair $(0, 1/2)$ reaches $\eta = 1/9$ only, i.e. $X \le Y^{4/9 - \varepsilon}$, "the ceiling of the route", and the obstruction is intrinsic ($K_0^2$ Farey features). The two statements are about different bookkeepings (193 counts only the exponential sum; 197 includes the $L^1$ cost of the boundary), so neither section is wrong, but the synthesis must not say that the conjectural pair gives the whole band: on every route we have, the top third ($X > Y^{4/9}$) is open even conditionally. The sentence "48 conditional on that conjecture is a statement we can write" therefore also needs the restriction.

File: `WINDOW_PARITY_25DEC.md`, line 241.

Old (verbatim):
```
which no known exponent pair reaches (van der Corput's pair gives $X < Y^{4/9}$, Huxley's and Bourgain's $X < Y^{0.46}$, the conjectural pair $(\varepsilon, 1/2 + \varepsilon)$ the whole band), and (ii)
```
New:
```
which no known exponent pair reaches (on the $\alpha$-line alone van der Corput's pair gives $X < Y^{4/9}$, Huxley's and Bourgain's $X < Y^{0.46}$ [193]; with the $L^1$ cost of the boundary counted, the Farey route of Theorem K reaches $X \le Y^{4/9 - \varepsilon}$ under the conjectural pair $(\varepsilon, 1/2 + \varepsilon)$ and no further, so the top third of the band is open even conditionally [197, unrefereed]), and (ii)
```

Old (verbatim, same line):
```
48 conditional on that conjecture is a statement we can write, without a point.
```
New:
```
48 conditional on that conjecture is a statement we can write for $X \le Y^{4/9 - \varepsilon}$, two thirds of the band in log measure, without a point; the top third needs a route that does not pay the Farey $L^1$ factor [197].
```

### A2. PLAN line 3 and LOCATOR line 168 carry the same claim in weaker words

PLAN line 3 says "48 conditional on it is writable without a point" with no range; LOCATOR line 168 ends with the $\alpha$-line statement "(section 193)" and the old "conjectural ceiling $X \le Y^{2/5}$ on the discrepancy route" that section 197 supersedes.

File: `PLAN_GAP_25DEC.md`, line 3.

Old (verbatim):
```
so 48 unconditional is equivalent in strength to progress on the exponent pair conjecture, and 48 conditional on it is writable without a point;
```
New:
```
so 48 unconditional is equivalent in strength to progress on the exponent pair conjecture, and 48 conditional on it is writable without a point for $X \le Y^{4/9 - \varepsilon}$ only (the Farey route's ceiling, section 197, unrefereed; the top third of the band stays open even conditionally);
```

File: `LOCATOR_THEOREMS_25DEC.md`, line 168 (Theorem K row).

Old (verbatim):
```
conjectural ceiling $X \le Y^{2/5}$ on the discrepancy route; on the $\alpha$-line alone the exponent pair $(1/6, 2/3)$ allows $X < Y^{4/9}$ and Huxley's or Bourgain's pairs $X < Y^{0.46}$ (section 193); score point 47 (section 178) |
```
New:
```
Farey route ([h159](../gap/h159/PROOF.md), section 197, unrefereed, referee h164): the tilted boundary removed by inclusion–exclusion over primitive Farey intervals, range $1/27$ with $(1/6, 2/3)$, $8/189$ Bourgain, ceiling $X \le Y^{4/9 - \varepsilon}$ under the conjectural pair (supersedes the ceiling $Y^{2/5}$ of the discrepancy route; the piece count and Bound B drop out); on the $\alpha$-line alone the exponent pair $(1/6, 2/3)$ allows $X < Y^{4/9}$ and Huxley's or Bourgain's pairs $X < Y^{0.46}$ (section 193); score point 47 (section 178) |
```
Also in the same row, the statement cell reads `$x \le Y^{1/3 + 2/135}$ $1/51$ with all inputs refereed (section 181)`: the two exponents stand side by side without a connective. Suggested: `$x \le Y^{1/3 + 1/51}$ (all inputs refereed, section 181; $1/27$ by the Farey route, section 197, unrefereed)`.

---

## B. Stale status and superseded statements

### B1. THEOREM_K_26DEC.md still calls h139 / Lemma D "unrefereed" in seven places although the Addendum (line 301) records the h147 referee (section 181)

Independent of h164. Lines 7, 182, 272, 273, 283, 286 (the piece-count row: Davenport–Schinzel step of h139 was in the h147 brief; h147's report covers Theorem 1, Corollary 2, Lemma D; the piece count $P \ll R^{4/3}$ is not listed in the Addendum, so leave 286 and 294 as "unrefereed" unless h147's REPORT.md covers it; check `gap/h147/REPORT.md` before changing those two).

Line 7, old:
```
uses in addition Lemma D of h139 (a Minkowski argument, reproduced in full in Section 4), which is unrefereed.
```
New:
```
uses in addition Lemma D of h139 (a Minkowski argument, reproduced in full in Section 4), refereed by h147 (section 181 of the log; see the Addendum), so both ranges now rest on refereed inputs and the two-range wording is kept only as a record of the order in which the inputs were checked.
```

Line 182, old:
```
with Lemma D, $\mathrm{Var}(a) \le 1.1447\,\gamma^{-1/3}$ (unrefereed).
```
New:
```
with Lemma D, $\mathrm{Var}(a) \le 1.1447\,\gamma^{-1/3}$ (refereed h147).
```

Line 272, old:
```
| proved (h139), unrefereed; $0$ mismatches |
```
New:
```
| proved (h139), refereed h147; $0$ mismatches |
```

Line 273, old:
```
| proved by Minkowski (h139), unrefereed; sharp constant $4/3$ computed |
```
New:
```
| proved by Minkowski (h139), refereed h147 (constant $3/2$ confirmed); sharp constant $4/3$ computed |
```

Line 283, old:
```
| proved modulo the same two inputs plus Lemma D (unrefereed); $11.8$ % of $\mu$ |
```
New:
```
| proved modulo the same two inputs plus Lemma D (refereed h147, section 181); $11.8$ % of $\mu$ |
```

Line 293 (open item 1), old:
```
1. *Referee Lemma D, Theorem 1 and Corollary 2* (h139). They are short and the checks are exact to $10^{-14}$, but one fork wrote them. When they pass, the extended range $1/51$ becomes the refereed range and the two-range statement collapses to one.
```
New:
```
1. *Referee Lemma D, Theorem 1 and Corollary 2* (h139): done, h147 (section 181), all hold with constant $3/2$. The extended range $1/51$ is the refereed range; the two-range statement stands only as a record.
```

Line 298 (open item 6), old:
```
This item closes with item 1.
```
New:
```
Closed with item 1 (h147).
```

### B2. THEOREM_K_26DEC.md ceiling $Y^{2/5}$ statements, superseded by section 197 (apply after h164, or with the label)

Lines 26, 212 (paragraph *Ceiling.*), 288, 295, 296. The Farey route (h159, section 197) is absent from the manuscript. Minimal fix: one paragraph in Section 7.4 or a second Addendum, plus a qualifier on the four ceiling statements.

Line 26, old:
```
it cannot reach past $X = Y^{2/5}$ even under the exponent-pair conjecture (Section 7.4), so everything above $X = Y^{2/5}$, three fifths of the band in log measure (and in particular the top third, $x > Y^{4/9}$), is outside its reach even under the exponent-pair conjecture.
```
New:
```
it cannot reach past $X = Y^{2/5}$ even under the exponent-pair conjecture (Section 7.4); the Farey route of the Addendum (h159, section 197 of the log, unrefereed) removes the tilted boundary and the piece count and reaches $\eta < 1/27$ with the pair $(1/6, 2/3)$ ($22$ % of $\mu$), $8/189$ with Bourgain's pair, and $X \le Y^{4/9 - \varepsilon}$ under the exponent-pair conjecture, which is that route's ceiling; the top third, $x > Y^{4/9}$, is outside the reach of both routes even under the exponent-pair conjecture.
```

Line 288, old:
```
| Ceiling $X \le Y^{2/5}$ under the exponent-pair conjecture | derived; the top third of the band is out of reach of this route |
```
New:
```
| Ceiling $X \le Y^{2/5}$ under the exponent-pair conjecture (discrepancy route); $X \le Y^{4/9 - \varepsilon}$ by the Farey route | derived; the Farey route (h159, unrefereed) supersedes the first ceiling; the top third of the band is out of reach of both routes |
```

Line 296, old:
```
4. *The top of the band and the depth channel.* Above $X = Y^{2/5}$ the residue route cannot work even conjecturally.
```
New:
```
4. *The top of the band and the depth channel.* Above $X = Y^{4/9}$ the residue route cannot work even conjecturally (the Farey route moved this threshold up from $Y^{2/5}$; h159, unrefereed).
```
Same item, old: `and the band between $Y^{2/5}$ and $Y^{4/9}$ is covered by neither route at present.` New: `and the band between $Y^{1/3 + 1/27}$ and $Y^{4/9}$ is covered unconditionally by neither route at present (conditionally, the Farey route covers it).`

Line 295 (open item 3): the "natural next attempt" (a direct exponential-sum treatment of the carry indicator summed over $k$) is what h159 carried out. Suggested prefix: `3. *The ceiling.* Carried out by the Farey route (h159, section 197, unrefereed): inclusion–exclusion over primitive Farey intervals; range $1/27$; new ceiling $Y^{4/9}$, intrinsic ($L^1$ factor $K_0$). The text below is the state before h159.`

Line 212 (*Ceiling.* paragraph) and line 210 (*Bound B ranges.*): add at the end of 212: `*(Superseded in range by the Farey route, Addendum: Bound B is not needed there.)*`

New Addendum to append (after line 301), label unrefereed:
```
*Addendum 2 (04:3x UTC).* The Farey route ([h159](../gap/h159/PROOF.md), section 197 of the log, unrefereed; referee h164): $1 - L_x$ on the strip $1 - \alpha \le T_0$ is the union over primitive $(k, j)$ of the Farey intervals $\{|k\beta' - j| < t - k^2\gamma\}$, depth $\le 3$, overlaps exactly Farey neighbours; the singles are untilted triangles, so the tilted-boundary cost of Section 5 and the piece count of Section 7.3 drop out. Range $\eta < (1 - k - l)/(3(1 - k + l))$ for a pair $(k, l)$: $1/27$ with $(1/6, 2/3)$, $8/189$ with Bourgain's pair, $1/9$ (i.e. $X \le Y^{4/9 - \varepsilon}$) under the exponent-pair conjecture, the ceiling of the route because the $L^1$ factor $K_0$ is intrinsic. $\delta' = 1/45 - 3\eta/5$. Numbers: primitive singles $0.63729 = (6/\pi^2)(8/15)(3/2)^{5/3}$, union $0.61782 = T_0 - c'$, pairs $0.01974$, triples $0.00029$ (units $\gamma^{1/3}$).
```

### B3. WINDOW_PARITY part 13, open item 6 (line 229) and LOCATOR line 169: Theorem Q constant $5.7q + 7$; section 198 gives $4.6q + 4$ (unrefereed)

Both constants are true bounds ($4.6q + 4 \le 5.7q + 7$), so this is not an error, only a weaker number. Add the sharper one with its label.

`WINDOW_PARITY_25DEC.md` line 229, old:
```
$E \ge Y^{1/3}/(5.7q + 7)$ at every $Y$ (Theorem Q via Lemma Q on sums of periodic functions [194, refereed 195]);
```
New:
```
$E \ge Y^{1/3}/(5.7q + 7)$ at every $Y$ (Theorem Q via Lemma Q on sums of periodic functions [194, refereed 195]; the exact threshold of Lemma Q gives $4.6q + 4$ and refutes the $\sqrt q$ hope [198, unrefereed]);
```

`LOCATOR_THEOREMS_25DEC.md` line 169, old:
```
$E \ge Y^{1/3}/(5.7q + 7)$ at every $Y$ for $q < Y^{1/4}/4$ (Theorem Q via Lemma Q,
```
New:
```
$E \ge Y^{1/3}/(5.7q + 7)$ at every $Y$ for $q < Y^{1/4}/4$, sharpened to $Y^{1/3}/(4.6q + 4)$ by the exact threshold $W^{\ast} = \lceil(g + 1)/2 + \delta\rceil$ of Lemma Q (section 198, unrefereed; quadratic in $q$, so no $\sqrt q$ constant) (Theorem Q via Lemma Q,
```

### B4. Section 190's header says "a polynomial constant for mixed moduli open"; section 194 closed it

Section 194's body says so ("section 190 had $e^{1.04q}$"), but a reader of 190 alone does not see it. Suggested one-line addition at the end of section 190's "Consequence for the plan" paragraph (GAP_25DEC.md, before `Score **47**.` of that section; the old text `moduli of size $Y^{\varepsilon}$ remain outside every lower bound we have. Score **47**.` is unique):
```
moduli of size $Y^{\varepsilon}$ remain outside every lower bound we have. *(Superseded: Theorem Q of section 194 gives a linear constant with no lcm; this section's exponential constant is kept as the record.)* Score **47**.
```

---

## C. Minor

### C1. Section 188 "The weights are arithmetic" has no pointer to the correction in 193
GAP_25DEC.md line 1881. Old (unique): `The weights are arithmetic, so the bound applies only through Theorem H's route:` New: `The weights are arithmetic (corrected in section 193: smooth bilinear sum plus an arithmetic remainder $\le 0.045\,\mu$), so the bound applies only through Theorem H's route:`

### C2. WINDOW_PARITY part 13 header time stale
Line 212, old: `## 13. Where this leaves the gap goal (score 47 of 50, 00:45 UTC, 26 December 2026)`. New: same with the time of the next sync (the "Added since 47" paragraph is dated "the night of 26 Dec" and covers [179–195]; after the sync extend to [179–198] or [179–20x]).

Line 239, old: `**Added since 47, the night of 26 Dec** [179–195]:` New: `**Added since 47, the night of 26 Dec** [179–198]:` and append to that paragraph: `; Theorem K by the Farey route, range $1/27$, ceiling $Y^{4/9}$ [197, unrefereed]; Lemma Q made exact, constant $4.6q + 4$ [198, unrefereed]`.

### C3. Section 194 header still carries both ranges
Header (line 1939) reads "non-trivial up to $q \approx Y^{1/3}/5.7$ (hypothesis $q < Y^{1/4}/4$, section 195)" which is right; the body still says "now up to $q = Y^{1/4}/6$" and "index up to $Y^{1/4}/6$" (two places), the pre-referee numbers. Old (unique): `non-trivial only for $q < 0.32\ln Y$; now up to $q = Y^{1/4}/6$)`. New: `non-trivial only for $q < 0.32\ln Y$; now with Taylor hypothesis $q < Y^{1/4}/4$, bound $\ge 1$ to $q \approx Y^{1/3}/5.7$, section 195)`. Old (unique): `congruence pieces of index up to $Y^{1/4}/6$, computes`. New: `congruence pieces of index up to $Y^{1/4}/4$, computes`.

### C4. Loops 1025–1038 not yet recorded
Sections 184–198 use loops 953–1024 with no duplicate and no gap. 1025–1028 (h163), 1029–1034 (h164), 1035–1038 (this pass) are assigned but not yet in GAP_25DEC.md: they go into sections 199–201. Next free loop: 1039.

### C5. Section 196 says "The Theorem K row waits for the Farey-route fork (h159)"
Section 197 arrived one minute later; the row (A2) is still the old one. Covered by A2.

---

## D. Checked and found consistent

1. Links: all 14 `../gap/hNNN/...` links in sections 184–198 resolve (h149–h162 directories present); THEOREM_K links h137, h139, h142, h145, h147, h149 resolve.
2. Control bytes: none in GAP_25DEC.md sections 184–198; no emphasis marker touching a `$`; no Unicode math in the new text.
3. Arithmetic, recomputed: $T_0 = (3/2)^{2/3} = 1.31037$; $K_0 = 1.14471$; singles $(6/\pi^2)(8/15)(3/2)^{5/3} = 0.63729$; union $T_0 - c' = 0.61783$ (197: $0.61782$); singles minus union $0.01946$ against pairs minus triples $0.01945$; $\delta'(1/27) = 1/45 - 1/45 = 0$ (range endpoint, consistent); $(1 - 1/6 - 2/3)/(3(1 - 1/6 + 2/3)) = 1/27$; $(1 - 1/2)/(3 \cdot 3/2) = 1/9$; Bourgain $(13/84, 55/84)$: $(16/84)/(3 \cdot 126/84) = 16/378 = 8/189 = 0.04233$.
4. Lemma Q exact threshold: $\Phi(q) = \sum_{m \le q}\varphi(m) = 10, 32, 128, 278, 490$ at $q = 5, 10, 20, 30, 40$; $\lfloor\Phi/2\rfloor + 1 = 6, 17, 65, 140, 246$ (198 ✓); $3q^2/\pi^2$ at $40$ is $486$ (✓ vs $490$); $8\sqrt{490} + 1 = 178 \le 4.6 \cdot 40 + 4 = 188$ (✓); $8\sqrt{W_q} + 1$ with $W_q = q(q + 1)/2 + 1$ is $\le 5.66q + 6.66$ for $q \ge 1$ (✓, 195).
5. Band shares: $6 \cdot 2/135 = 8.9$ %, $6/51 = 11.8$ %, $6/27 = 22.2$ % (197 "22 %") ✓.
6. Trivial bound: $0.519/c' = 0.749 = 0.75\,\mu$ ✓ (188).
7. Section 184 cross-reference "sub-problem of section 38": section 38 ("No better coordinates") holds the Li sub-problem (line 492) ✓.
8. Section 194 header vs 195: consistent after the main session's amendment.
9. Section 191's tent weight: $\frac14(2^{4/3} - 1) \cdot$ (mass check) $= 0.790106$ reproduced from $\int_{1/8}^{2}$ of the stated $w$ in $d\ln t$: $\frac14\left[\int_{1/8}^{1/4}((8t)^{4/3} - 1)\frac{dt}t + \int_{1/4}^{1}(2^{4/3} - 1)\frac{dt}t + \int_1^2(2^{4/3} - t^{4/3})\frac{dt}t\right] = \frac14[(3/4)(2^{4/3} - 1) - \ln 2 + (2^{4/3} - 1)\ln 4 + 2^{4/3}\ln 2 - (3/4)(2^{4/3} - 1)] = \frac14[(2^{4/3} - 1)\ln 4 + (2^{4/3} - 1)\ln 2] = \frac34(2^{4/3} - 1)\ln 2 = 0.7901$ ✓.

Order of application for the main session: B1 now (independent); A1, A2, B2, B3, C2 after h164 reports (or now with the "unrefereed" labels as written); B4, C1, C3 now; C4 with sections 199–201.
