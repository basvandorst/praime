# h202: second referee of PAPER_HULL_26DEC.md (loops 1243–1248, 26 Dec 2026, 10:41 UTC)

Read whole against THEOREM_K_26DEC.md, THEOREM_N_26DEC.md, gap/h199/PROOF.md, gap/h200/REPORT.md, gap/h198/REVIEW.md and GAP_25DEC.md 234–235, 240–241. Of h198's 28 New texts, 22 are present verbatim and 6 were superseded by h201's later replacements (checked: the h201 versions are in place); none broke the flow. Every Old below occurs exactly once in the paper.

Counts: A 7 (two serious: A1, A2), B 3, C 1, D 0, E 0, F 2, G 2. Total 15 edit pairs plus one optional move.

## Referee summary (as for a journal)

The paper proves an exact closed form for the local vertex condition of the integer hull under a hyperbola (Theorem 3.2, Lemma 3.4) and uses it in two ways: Theorem K, an asymptotic with the exact constant at every integer $N$ on blocks $X \le N^{1/3 + 1/27}$, modulo the exponent pair $(1/6, 2/3)$ and Vaaler's approximation; and Theorem R, a reduction of the block fluctuation on the rest of the range to one explicit sum. The exact formula, the Farey decomposition with its depth-3 and Farey-neighbour lemmas, and the divisor-set lemma for the exceptional set (Lemma 2.3) are correct and well presented. Two points must be repaired before the paper can be accepted. (i) Theorem R is stated as proved modulo Huxley's theorem and one computed lemma, but its resolved-passage bound (Proposition 6.3) rests on the Fresnel closed form (6.1), which the paper itself labels *derived* and confirms only numerically; the statement and abstract must name this input. (ii) The Fourier form of the narrow sum (Section 7.2, Theorem N as displayed in 1.2) drops the phase correction $q(t)$ with the claim $\max q \le 3.5\gamma^{1/3}$; the paper's own bound $\gamma t_{\max}^2 \le 0.43/(k^2\gamma^{1/3})$ gives $\max q \approx 2.2$ at $k = k_1$, so $q$ is $O(1)$ on the narrow passages with $k < 0.44\gamma^{-1/3}$ and the displayed weights are wrong there; the repair is to keep $e(mq(x))$ inside the weights (they stay independent of the phase $c_0$, and the random-regime analysis of 7.3 is unaffected). With these two corrections, a cleaner treatment of the forward references in Lemma 2.3, and the smaller items below, I recommend acceptance after **minor revision**; the two corrections do not change the main results but change their labels.

## A. Mathematics

**A1 (serious: Theorem R's inputs are understated).** THEOREM_N Section 0 labels Theorem R "proved modulo the inputs named in each line" and lists (ii) the resolved passages as *derived, refereed* and (iv) the Riemann-sum remainder as *derived*. The paper's Theorem R names only Huxley and Lemma E. Proposition 6.3 is labelled *derived* in the paper itself (Section 6.3), and its input (6.1)/(6.2) is "*Derived; confirmed under registered predictions*". The trivial bound over the resolved passages is $\approx 0.12X^{1/2}N^{1/6}$ (fraction $0.24\gamma^{1/6}$ of the block in resolved cells, times $|I|/2$ per passage), which is $N^{5/12}$ at the top and does not give $o(N^{1/3})$; so the derived law is a genuine input.

File: `PAPER_HULL_26DEC.md`
Old:
```
where $C_{\rm nar}$ is the *narrow-passage sum* of Definition 7.1, an explicit sum of $\asymp N^{1/3}$ bounded terms. The error bound uses Huxley's lattice-point theorem (2003; the exponent $131/416$) and, on the top block only, a computed lemma on the running mean of the Farey envelope (Lemma E, Section 6.4); the exceptional set of the local model is the divisor set of Lemma 2.3 (proved), below $N^{\eta + \varepsilon}$ on every block.
```
New:
```
where $C_{\rm nar}$ is the *narrow-passage sum* of Definition 7.1, an explicit sum of $\asymp N^{1/3}$ passage sums of root-mean-square size about $1$. The error bound uses three inputs: Huxley's lattice-point theorem (2003; the exponent $131/416$); the Fresnel closed form (6.1) for the resolved passages, which is derived from the local law of Proposition 6.2 by a Riemann sum and confirmed under registered predictions but not proved with an explicit error (Proposition 6.3 and the remainder term $0.06N^{1/2}X^{-1/2}$ depend on it); and, on the top block only, a computed lemma on the running mean of the Farey envelope (Lemma E, Section 6.4). The exceptional set of the local model is the divisor set of Lemma 2.3 (proved), below $N^{\eta + \varepsilon}$ on every block.
```

File: `PAPER_HULL_26DEC.md`
Old:
```
i.e. $|E| \ll N^{1/3 - \min(0.0184, \eta/4) + \varepsilon}$ on $X = N^{1/3 + \eta}$ (Huxley's saving binds for $\eta \ge 0.074$, the resolved bound below). This proves Theorem R, modulo Huxley's theorem and, on the top block, Lemma E; the exceptional set enters through Lemma 2.3 (proved). $\square$
```
New:
```
i.e. $|E| \ll N^{1/3 - \min(0.0184, \eta/4) + \varepsilon}$ on $X = N^{1/3 + \eta}$ (Huxley's saving binds for $\eta \ge 0.074$, the resolved bound below). This proves Theorem R, modulo Huxley's theorem, the Fresnel closed form (6.1) behind Proposition 6.3 (derived), and, on the top block, Lemma E; the exceptional set enters through Lemma 2.3 (proved). $\square$
```

File: `PAPER_HULL_26DEC.md`
Old:
```
For the remaining blocks we prove a reduction, modulo Huxley's lattice-point theorem and, on the top block, one computed lemma: the deviation of the block count from its deterministic main term equals, up to an error $O(N^{1/3 - \delta(\eta) + \varepsilon})$ at every $N$,
```
New:
```
For the remaining blocks we prove a reduction, modulo Huxley's lattice-point theorem, a Fresnel-integral law for the passages of small Farey denominator (derived and confirmed numerically) and, on the top block, one computed lemma: the deviation of the block count from its deterministic main term equals, up to an error $O(N^{1/3 - \delta + \varepsilon})$ at every $N$, $\delta = \min(0.0184, \eta/4)$,
```
(This also fixes the notation clash: $\delta(\eta)$ denotes the discrepancy saving $\tfrac1{21} + \tfrac{4\eta}7$ everywhere else in the paper.)

**A2 (serious: the phase correction $q$ is not small on the narrow passages with small $k$).** Section 7.2 claims $\max q \le 3.5\gamma^{1/3}$. THEOREM_N Proposition 4.2 derives $\max q \le T_0 + 0.43/(k^2\gamma^{1/3})$ and then asserts that $k \ge k_1$ makes the last term $\le 2.2\gamma^{1/3}$. That is an error of a factor $\gamma^{-1/3}$: at $k = k_1 = 0.44\gamma^{-1/6}$, $0.43/(k_1^2\gamma^{1/3}) = 0.43/0.194 = 2.2$, a constant. The bound $\max q \le 3.5\gamma^{1/3}$ holds only for $k \ge 0.44\gamma^{-1/3} = 0.39K_0$; for $k_1 < k < 0.39K_0$ one has $\max q$ between $3.5\gamma^{1/3}$ and $2.2 + T_0$ (and $\approx 1$ at $k_1$ with the measured half-length $0.44\gamma^{-2/3}/k$). Consequences: the error $E_q = O(|I|\gamma^{1/6}) + O(1)$ of the truncated Fourier form is false for those $k$ (it would be $O(|I|M\max q)$, larger than $|I|$), and the displayed weights $w_{m,k}(j; n) = \sum_{x \in I}e(-mjx/k)$ are not the right weights there. The repair is harmless for the structure: since $q$ depends on $x$ and not on $c_0$, $e(m(c_0 - jx/k + q(x))) = e(mc_0)\,e(-mjx/k + mq(x))$, so the exact form holds with the phase-corrected weights $w_{m,k}(j; n) = \sum_{x \in I_{k,n,j}}e(-mjx/k + m\,q(x - x_\ast))$, which are still independent of $c_0$, still bounded by $|I|$, and reduce to the additive-character sums up to a relative error $2\pi|m|\max q \le 22|m|\gamma^{1/3}$ when $k \ge 0.39K_0$. The random-regime discussion (7.3) uses only that the weights do not depend on $c_0$, so it stands. Edits:

File: `PAPER_HULL_26DEC.md`
Old:
```
On a narrow passage the correction $q(t) = \gamma_\ast t^2 + k^2\gamma_\ast + 2k\gamma_\ast|t|$ satisfies $\max q \le 3.5\,\gamma^{1/3} = O(1/K_0)$. Expanding $\psi$ in its Fourier series,

$$B_{k,n,j} = \sum_{m \ne 0}\frac{-e(mc_0)}{2\pi im}\,G_m(I_{k,n,j}, j/k) + E_q,\qquad G_m(I, j/k) = \sum_{x \in I}e(-mjx/k),\quad |G_m| \le \min\bigl(|I|, 1/(2\|mj/k\|)\bigr),$$

with $|E_q| = O(|I|\gamma^{1/6}) + O(1)$ on truncating at $|m| \le \gamma^{-1/6}$. $G_m$ depends on $j$ only through $mj \bmod k$ and on the end points of $I$, not on $c_0$. Hence
```
New:
```
On a narrow passage the correction $q(t) = \gamma_\ast t^2 + k^2\gamma_\ast + 2k\gamma_\ast|t|$ satisfies $\max q \le T_0 + 0.43/(k^2\gamma^{1/3})$ (from the cell half-length $t_{\max} \le (T_0 - k^2\gamma)/(2k\gamma)$), which is $\le 3.5\,\gamma^{1/3} = O(1/K_0)$ for $k \ge 0.44\,\gamma^{-1/3} = 0.39K_0$ but of order $1$ for $k$ near $k_1$ ($2.2 + T_0$ at $k = k_1$). We therefore keep $q$ inside the weights. Expanding $\psi$ in its Fourier series and using that $q$ depends on $x$ and not on $c_0$,

$$B_{k,n,j} = \sum_{m \ne 0}\frac{-e(mc_0)}{2\pi im}\,G_m(I_{k,n,j}, j/k) + E_q,\qquad G_m(I, j/k) = \sum_{x \in I}e\bigl(-mjx/k + m\,q(x - x_\ast)\bigr),\quad |G_m| \le |I|,$$

with $|E_q| = O(|I|/M) + O(1)$ on truncating at $|m| \le M$ and smoothing the cut (Vaaler). For $k \ge 0.39K_0$ the phase $mq$ may be dropped at a relative cost $22|m|\gamma^{1/3}$, and $G_m$ is then the additive-character sum $\sum_{x \in I}e(-mjx/k)$, bounded by $\min(|I|, 1/(2\|mj/k\|))$. $G_m$ depends on $j$ only through $mj \bmod k$ and on the end points of $I$ (and, for $k < 0.39K_0$, on the quadratic phase along $I$), not on $c_0$. Hence
```

File: `PAPER_HULL_26DEC.md`
Old:
```
the sum of Theorem N, with $w_{m,k}(j; n) = G_m(I_{k,n,j}, j/k)$. *Derived.* The truncation bookkeeping is written out for $\eta > 1/12$ (with $M$ chosen passage by passage the total $\sum E_q$ is $O(N^{1/3 - \eta + 1/12})$); for smaller $\eta$ Theorem R is read with $C_{\rm nar}$ as the exact sum of passage sums, and the Fourier form is the structural description.
```
New:
```
the sum of Theorem N, with $w_{m,k}(j; n) = G_m(I_{k,n,j}, j/k)$. *Derived.* The truncation bookkeeping is written out for $\eta > 1/12$ (with $M$ chosen passage by passage the total $\sum E_q$ is $O(N^{1/3 - \eta + 1/12})$); for smaller $\eta$ Theorem R is read with $C_{\rm nar}$ as the exact sum of passage sums, and the Fourier form is the structural description. An earlier version dropped $q$ from the weights for all narrow passages on the strength of the bound $\max q \le 3.5\gamma^{1/3}$, which holds only for $k \ge 0.39K_0$.
```

File: `PAPER_HULL_26DEC.md`
Old:
```
with $k_1 = 0.44\,\gamma^{-1/6}$, $K_0 = 1.14\,\gamma^{-1/3}$, and geometric weights $w_{m,k}(j; n) = \sum_{x \in I}e(-mjx/k)$ over explicit sets $I$ of $\approx 0.88\,\gamma^{-2/3}/k$ integers, each a union of at most three runs (Section 6.1).
```
New:
```
with $k_1 = 0.44\,\gamma^{-1/6}$, $K_0 = 1.14\,\gamma^{-1/3}$, and weights $w_{m,k}(j; n) = \sum_{x \in I}e(-mjx/k + m\,q(x - x_\ast))$ over explicit sets $I$ of $\approx 0.88\,\gamma^{-2/3}/k$ integers, each a union of at most three runs (Section 6.1); here $q$ is the quadratic correction of Proposition 6.2, and for $k \ge 0.39K_0$ the weights are additive-character sums $\sum_{x \in I}e(-mjx/k)$ up to a relative error $O(|m|\gamma^{1/3})$ (Section 7.2).
```

File: `PAPER_HULL_26DEC.md`
Old:
```
is a single exponential sum with phases $2m\sqrt{N(nk + j)/k}$ and additive-character weights.
```
New:
```
is a single exponential sum with phases $2m\sqrt{N(nk + j)/k}$ and weights that are additive-character sums along the passages (with a quadratic phase correction on the passages of small denominator).
```

Note for THEOREM_N_26DEC.md (out of scope, one sentence): Proposition 4.2's "$k \ge k_1$ makes the last term $\le 2.2\gamma^{1/3}$" must read "$\le 2.2$, so $\max q \le 3.5\gamma^{1/3}$ only for $k \ge 0.44\gamma^{-1/3}$"; the same repair of the weights applies there.

**A3 (Lemma 2.3: forward references, undefined $m(\beta')$, "for all $k \ge 1$", and the $\gamma \ge 1/2$ clause in the wrong step).** Lemma 2.3 uses Theorem 3.2, Lemma 3.4, the notation $m(\beta')$ (first defined, as $m_W$, in Theorem 3.2 and as $m$ in Section 4) and $K_0$ (defined in 1.2). Forward references are acceptable since Theorem 3.2 and Lemma 3.4 concern the model indicator $\Phi$ only and do not use Lemma 2.3, but the paper should say so. Step (a) also cites Lemma 3.4 (for $k_0 \le K_0$), yet the $\gamma \ge 1/2$ repair is placed inside step (b) only. "For all $k \ge 1$" in (b) is more than Theorem 3.2 gives ($k \le W$); $k \le R_{\rm loc} \le W$ is all that is used.

File: `PAPER_HULL_26DEC.md`
Old:
```
*Proof.* Exact heights are $H_k = n - kB + \hat h_k$, $\hat h_k = \lfloor u_k + \rho_k\rfloor$, $u_k = \alpha - k\beta' + k^2\gamma$; the model heights are $n - kB + \lfloor u_k\rfloor$.
```
New:
```
*Proof.* We use Theorem 3.2 and Lemma 3.4 below, which concern the model indicator $\Phi$ alone and do not depend on this lemma; $m_W(\beta') = \min_{1 \le k \le W}(k^2\gamma + \|k\beta'\|)$ is the quantity of Theorem 3.2. When $\gamma \ge 1/2$ (the first $26$ % of the bottom block, $x < (2N)^{1/3}$) Lemma 3.4 is not available, but then $k^2\gamma \ge 2$ for $k \ge 2$, so the minimiser is $k_0 = 1$ and every inequality below that is needed for $k \ge 2$ holds trivially ($(10/11)k^2\gamma \ge 1.82 > 1$); we assume $\gamma < 1/2$ from now on. Exact heights are $H_k = n - kB + \hat h_k$, $\hat h_k = \lfloor u_k + \rho_k\rfloor$, $u_k = \alpha - k\beta' + k^2\gamma$; the model heights are $n - kB + \lfloor u_k\rfloor$.
```

File: `PAPER_HULL_26DEC.md`
Old:
```
(a) $\Phi = 0$. Then $\alpha < 1 - m(\beta')$, so for a minimiser $k_0 \le K_0 < K_1$ (Lemma 3.4),
```
New:
```
(a) $\Phi = 0$. Then $\alpha < 1 - m_W(\beta')$, so for a minimiser $k_0 \le K_0 < K_1$ (Lemma 3.4),
```

File: `PAPER_HULL_26DEC.md`
Old:
```
(b) $\Phi = 1$. Then $\alpha \ge 1 - k^2\gamma - \|k\beta'\|$ for all $k \ge 1$ and $\alpha \ge 1 - 1.3104\gamma^{1/3}$ (Lemma 3.4; for $\gamma \ge 1/2$, the first $26$ % of the bottom block, Lemma 3.4 is not available, but then $k_0 = 1$ and $(10/11)k^2\gamma \ge 1.82 > 1$ for every $k \ge 2$, so both steps hold trivially). The sufficiency half of Theorem 3.2 gives $F_j \ge 1$ and $G_k \ge 0$ for all $j, k \ge 1$.
```
New:
```
(b) $\Phi = 1$. Then $\alpha \ge 1 - k^2\gamma - \|k\beta'\|$ for all $1 \le k \le W$, hence for all $k \le R_{\rm loc} \le W$, and $\alpha \ge 1 - 1.3104\gamma^{1/3}$ (Lemma 3.4). The sufficiency half of Theorem 3.2 gives $F_j \ge 1$ and $G_k \ge 0$ for all $1 \le j, k \le W$.
```

Optional (not required): move the block from "**Lemma 2.3 (the exceptional set).**" through "...with the bound met by a factor $10^2$ to $10^5$." to a new Section 3.6 "The exceptional set is a divisor set" after Section 3.5, renumbering Lemma 2.3 to Lemma 3.6 in its nine occurrences (lines 27, 41, 51, 89, 101 twice, 185, 366, 370) and leaving in 2.3 the two sentences at lines 97–101 with "Lemma 3.6 below". With the sentence added above this is a matter of taste.

**A4 (notation $R$ versus $R_{\rm loc}$).** Section 2.1 defines $R(x) = 2x^{3/2}/\sqrt N$ and $W = 1.5R + 3$; Lemma 2.1 allows any $R \ge 2.1x^{3/2}/\sqrt N + 1$; Lemma 2.3 writes $R_{\rm loc}(x) = 2.1x^{3/2}N^{-1/2} + 1$ "of Lemma 2.1". Define it once.

File: `PAPER_HULL_26DEC.md`
Old:
```
The *locality radius* is $R(x) = 2x^{3/2}/\sqrt N = 2/\sqrt{\gamma_x}$, the *window* half-width $W = 1.5R + 3$.
```
New:
```
The *locality radius* is $R(x) = 2x^{3/2}/\sqrt N = 2/\sqrt{\gamma_x}$, the *local window* $R_{\rm loc}(x) = 2.1x^{3/2}/\sqrt N + 1$ (Lemma 2.1), and the *model window* half-width $W = 1.5R + 3 \ge R_{\rm loc}$.
```

**A5 (Section 4 at $\gamma \ge 1/2$).** Section 4.1 invokes Lemma 3.4 ("$L_x = 1$ forces $t \le T_0$", "$E_{k,j}$ non-empty only for $k < K_0$") on the whole bottom block, but Lemma 3.4 is stated for $\gamma < 1/2$. For $\gamma \in [1/2, 1]$ both statements hold trivially ($T_0 \ge 1.04 > t$; $K_0 \le 1.44$ so only $k = 1$, which is the minimiser).

File: `PAPER_HULL_26DEC.md`
Old:
```
By Lemma 3.4, $L_x = 1$ forces $t \le T_0$ and
```
New:
```
By Lemma 3.4 (for $\gamma \ge 1/2$, on the first $26$ % of the bottom block, trivially: $T_0 > 1 > t$ and $K_0 < 1.45$, so only $k = 1$ occurs), $L_x = 1$ forces $t \le T_0$ and
```

**A6 (Theorem R: "bounded terms").** The narrow passage sums are bounded only by the discrepancy of the rotation $j/k$ over $|I|$ terms ($\asymp\ln^2k$ on average, Section 6.3), not uniformly. Fixed in the A1 edit of the Theorem R statement ("passage sums of root-mean-square size about $1$"). The same phrase in Open problem 1:

File: `PAPER_HULL_26DEC.md`
Old:
```
1. **Theorem N.** Single-$N$ cancellation by any power in a sum of $\asymp N^{1/3}$ bounded terms with phases
```
New:
```
1. **Theorem N.** Single-$N$ cancellation by any power in a sum of $\asymp N^{1/3}$ terms of root-mean-square size about $1$ with phases
```

**A7 (Section 7.4: "flat in $h$ up to $h \approx K_0/2$").** Section 235 gives $0.277$ at $h = 1, 3, 10, 30$ and $0.245$ at $h = 64$ with $K_0 = 114.5$, and h194 states "flat up to $h \approx K_0/4$". $0.245/0.277 = 0.88$ at $h = 0.56K_0$ is already the decay.

File: `PAPER_HULL_26DEC.md`
Old:
```
flat in $h$ up to $h \approx K_0/2$ and decaying like $(K_0/h)^{0.8}$ beyond
```
New:
```
flat in $h$ up to $h \approx K_0/4$ and decaying like $(K_0/h)^{0.8}$ beyond
```

## B. Flow and duplication

**B1 (Section 3.5, garbled sentence).**

File: `PAPER_HULL_26DEC.md`
Old:
```
this happens at rate $0.4$–$0.5$ per divisor, and exactly one such tie occurs per block at the end of the band.
```
New:
```
this happens at rate $0.4$–$0.5$ per divisor; in addition the truncation of the hull at the end of the band produces exactly one mismatch, at the last point $x = A$.
```

**B2 (the registered check of Lemma 2.3 is reported three times: Section 2.3 line 115, Section 3.5, and implicitly Appendix B).** Acceptable, but Section 3.5's parenthesis should point to 2.3 rather than repeat the numbers.

File: `PAPER_HULL_26DEC.md`
Old:
```
below every error term of Theorems K and R. (Derived; checked at $N$ near $10^9$ in eight structured families and at seven $N$ up to $2\cdot10^{11}$.) This remark describes which elements of the divisor set of Lemma 2.3 are actual mismatches; the proofs use only Lemma 2.3.
```
New:
```
below every error term of Theorems K and R. (Derived; checked at $N$ near $10^9$ in eight structured families and in the registered check reported after Lemma 2.3.) This remark describes which elements of the divisor set of Lemma 2.3 are actual mismatches; the proofs use only Lemma 2.3.
```

**B3 (Section 1.2, Theorem K paragraph: "with no exceptional set" is ambiguous after Lemma 2.3 introduced an exceptional set of $x$).**

File: `PAPER_HULL_26DEC.md`
Old:
```
this is the asymptotic $c'N^{1/3}\ln 2$ with the exact constant, at every $N$, with no exceptional set, on $N^{1/3 + \varepsilon} < x \le N^{1/3 + 1/27}$
```
New:
```
this is the asymptotic $c'N^{1/3}\ln 2$ with the exact constant at every $N$ (no exceptional set of $N$), on $N^{1/3 + \varepsilon} < x \le N^{1/3 + 1/27}$
```

No orphaned "divisor-tie statement", "Section 3.5 as input", "as we shall see" or "crude bound" remains (grep).

## C. Numbers

All numbers introduced since h198 trace to h199/h200/235 ($2.41$, $2.4012$, $1.2006$, $277$, $1248$, $10^2$–$10^5$, $1.15N^{1/6} + 4$, $2.2\cdot10^5$, $26$ %, $1.82$, $0.277$, $0.329$, $1.43$, $0.79$, $1.25N^{1/3}$, $0.67K_0$, $0.19K_0$, the small-$R$ shares). One number is not in any source:

**C1.** Section 7.2 "$\max q \le 3.5\gamma^{1/3}$" traces to THEOREM_N Proposition 4.2, whose derivation is wrong (A2). After the A2 edit the number appears only with its correct range of validity.

## D. Leaks and tone

None found: no agents, forks, loops, scores, plan, locator, primes (the word "primes" appears only as a family name in the structured-$N$ test), no "tonight"/"this morning". "Registered" and "companion manuscript [ref]" are defined in 1.4 and 1.1.

## E. GitHub LaTeX hygiene

Clean: no emphasis touching `$`, no Unicode math, `\lvert` in all table cells, `^{\ast}` throughout.

## F. Abstract and introduction

**F1.** Fixed by the A1 abstract edit (Theorem R's derived input named; $\delta$ clash removed) and the A2 edit (weights).

**F2 (1.1 "Nothing of the kind was known for every $N$" is stronger than 1.3's "we have not searched for them systematically").**

File: `PAPER_HULL_26DEC.md`
Old:
```
Nothing of the kind was known for every $N$: the standard tools give the order of magnitude at every $N$ and the constant on average, as in the lattice-point problems from which this one descends.
```
New:
```
We are not aware of an asymptotic with a constant at every $N$: the standard tools give the order of magnitude at every $N$ and the constant on average, as in the lattice-point problems from which this one descends.
```

## G. Prior art

**G1.** Balog–Bárány (order $N^{1/3}\log N$ for the full hull) and Alcántara–Blanco–Criado–Santos (bounds $2N^{1/3} - 2$ and $CN^{1/3}(\log_2N + 2)$, $O(\log N)$ per vertex) are stated as in GAP 142, 149, 150, 1733 (read from the papers there). Balog–Deshouillers for the disc: stated as recalled; the paper should mark the citation.

File: `PAPER_HULL_26DEC.md`
Old:
```
For the disc, Balog and Deshouillers determined the vertex count on average over the radius, with a constant $I = 2.712521697793\ldots$ given by an explicit integral.
```
New:
```
For the disc, Balog and Deshouillers determined the vertex count on average over the radius, with a constant $I = 2.712521697793\ldots$ given by an explicit integral [reference to be completed].
```

**G2.** No "first" or "new" claim is made beyond 1.3, which is hedged correctly after F2. The almost-every law and the $c'$ identification are attributed to the companion manuscript in 1.1, Proposition 3.5 and Appendix A: consistent.

## Labels

A1, A2: mathematical/labelling errors, confirmed from the paper's own formulas and THEOREM_N Proposition 4.2 ($0.43/(k_1^2\gamma^{1/3}) = 2.2$, arithmetic). A3–A7, B1–B3, F2, G1: presentation. No computation beyond arithmetic.
