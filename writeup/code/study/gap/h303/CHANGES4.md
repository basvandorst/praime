# Revision 4 of the barrier paper — what changed and what forced it

Started as a **byte-for-byte copy** of `../h292/PAPER_BARRIER_REV3.md` (md5 verified identical before
editing): 1147 lines -> 1407. **No proposition's mathematics moves.** Nine changes, each with the
section that forces it.

| # | change | forced by |
|---|---|---|
| 1 | **The header.** Revision 3 never renamed itself — it self-identifies as "Proposed revision 2" and contains **no occurrence of the string "revision 3"**, so revisions 2 and 3 cannot be told apart by their preambles. Renamed, with the lineage 1 -> 2 -> 3 -> 4 and the correction noted for a reader diffing. | found here |
| 2 | **"reachable by nothing known" struck** in §5, and the "No exponent pair, no $A$- or $B$-process, no stationary phase" sentence replaced by a pointer. The van der Corput derivation itself **stands**; what was wrong was the inference from it, van der Corput not being what is known. | 343 (and 284, which had it first) |
| 3 | **New §5.1a**, the substantive replacement: (i) the admissibility hypothesis is **satisfied** — stated as a positive fact where it was an open worry; (ii) the criterion $2p+q<1$ with $\delta = (1-(2p+q))/6$, the forced convention, and the eight-row pair table — **BI applies and is worse than classical $AAB$**, the closure giving $\delta \approx 0.012609$ rather than $1/84$; (iii) the weight's total variation as the real obstruction, with the hump escape closed. Ends on §343's sentence: *the target is a weighted sum, and every tool is for unweighted ones*. | 343 |
| 4 | **New §5.1b**: Proposition R, Corollary B ($-1/4$ exactly), Proposition BC ($g(c)$, with the minimum's **exact** value $\tfrac{67}{27}-\tfrac{28\sqrt7}{27}$, new here), the exact block variance in two closed forms, and the **dissolution** — the paper now carries **no claim of residual super-cancellation**, and records that $V\approx n(1+2\sum\rho)$ is wrong for a rotation. Also corrects two readings of the measurement: the range is not one, and the drift is not a drift. | 342, 344 |
| 5 | **New §5.1c**: the deficit's four localisations as **four axes, never multiplied**, with the two-of-four correction — the $8\,\%$ sign bias is a **null** and §284's triangle inequality an **identification**, neither a factor — and the explicit caution that §339's $1.26$ and §342's $\sqrt2$ are one effect. | 345 |
| 6 | **New §2.x**: the exact-polynomial-partition class — Proposition RL, the wrap-class method and its $Y^{1/3}$ price located at the band's **top endpoint**, the $K_1/K_2/K_3$ table, $\Theta_d(\sqrt Y)$ as a factor $Y^{1/6}$ **above** the baseline, the corrected constant $0.246671637$, and the vertex bound as **valid and vacuous**. Also states what it does **not** bind. | 338, 340, 345 |
| 7 | **The reading debts rewritten.** Three of the four carried into revision 3 are now cited **and corrected**: Coppersmith's dimension grows like $\log N$ and his bound is a *relative* precision; the $N^{\beta^2/d}$ form is **Cohn–Heninger's**, not Howgrave-Graham's, and the ACD theorem is CaLC 2001; Hafner–McCurley is **proved under ERH**, not heuristic. The twisted divisor-sum debt closes **in the negative**, and the name *Estermann* is wrong for it. | 341 |
| 8 | **Four new rows in "What is proved"** (22–25: Proposition RL and the interval count; Proposition R; Corollary B / Proposition BC; the exact variance and the dissolution). | 338–345 |
| 9 | **Seven new rows in Corrections**, five against revision 3 or its own sources, plus a **sixth axis in "The limits of this paper"**: *a median statistic read against a mean-scaled null*. That axis is new in kind — none of the five existing axes catches it, and it is what retired two findings. | 337, 340, 342, 344, 345 |

## Contradictions found, not papered over

1. **The one the brief sent me to apply is real and is ours.** §328 item 4 and §284's own correction
   contradict each other on a load-bearing point; §343 showed the later section is the wrong one, and
   the main session struck its headline in the log. Revision 3 had taken §328's side and put
   "reachable by nothing known" into the paper's most prominent paragraph about point 48. Fixed in
   changes 2 and 3.
2. **Revision 3's header is wrong about which revision it is** (change 1). Found here, not reported
   by its author.
3. **§342 and §344 disagree, and §344 is right.** §342 identified its own factor $2.8$ as a live
   effect and attributed the first-piece behaviour to a mechanism §344 then showed cannot be it —
   at the band top $\beta \to 1$, the rotation step is $\equiv 0$ and $V \to n^2$, so the first
   piece has *no* cancellation. Recorded as a supersession, which is what I registered as the likely
   shape (prior $0.70$), not as a retraction of Proposition R, which stands.

## What this revision does not do

- It does not touch `notes/PAPER_BARRIER_27DEC.md` or `notes/PLAN_GAP_25DEC.md` (Bas's), nor the
  earlier revisions in `../h279`, `../h286`, `../h292`.
- It does not rebuild Hypothesis K's measured evidence (§328's passage machinery), §343's sums, or
  §344's mean/median table. See `CHECKS4.md` for the full quoted-versus-rebuilt split.
- It leaves §345's inherited gap open and says so in the text: $K_1/\sum\lVert\gamma\rVert\to1$ is
  measured, not proved.
