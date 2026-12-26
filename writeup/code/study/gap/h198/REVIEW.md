# Referee report on PAPER_HULL_26DEC.md (h198, loops 1219–1224)

Sources read whole: `PAPER_HULL_26DEC.md`, `THEOREM_K_26DEC.md`, `THEOREM_N_26DEC.md`, `GAP_25DEC.md` sections 226, 228, 234, 235, `gap/h195/OUTLINE.md`. No computation beyond checking stated numbers.

Counts: A (mathematics / stronger than source) 6; B (untraceable or stale numbers) 2; C (overclaims in prose) 7; D (process leaks) 3; E (LaTeX hygiene) 1 (three cells); F (structure) covered by C1, C6, no separate edit. Every "Old" below occurs exactly once in the paper.

## Arithmetic verified (no edit)

- $(1 - 1/6 - 2/3)/(3(1 - 1/6 + 2/3)) = (1/6)/(9/2) = 1/27$; Bourgain $(13/84, 55/84)$: $(16/84)/(3 \cdot 126/84) = 16/378 = 8/189$; conjectural $(0, 1/2)$: $(1/2)/(3/2) = 1/9$.
- $\delta' = (2/5)(1/18 - 3\eta/2) = 1/45 - 3\eta/5$; routes cross at $43\eta/70 = 1/630$, $\eta = 1/387$.
- $c' = 2^{4/3}I/\pi^2 = 2.519842 \times 2.712522/9.869604 = 0.692543$; $T_0 - c' = 1.310371 - 0.692543 = 0.617828$; singles limit $\frac6{\pi^2}\frac8{15}(3/2)^{5/3} = 0.607927 \times 0.533333 \times 1.965556 = 0.637289$; $\|C_2\|_2^2 = 0.019750 + 6 \times 0.000293 = 0.021508$.
- $1/T_0 = 0.7631$; $K_0T_0 = 3/2$; $\rho K_0 = 0.6925 \times 1.1447 = 0.793$; $1.43/1.1447 = 1.25$; $3/1.1447 = 2.62$; $1.1447/3 = 0.38$.
- $\mathrm{rms}\,F = (1/(\pi\sqrt2))\sqrt{\zeta(3)/2} = 0.225079 \times 0.775260 = 0.17450$.
- Huxley savings: $1/3 - 131/416 = 23/1248 = 0.01843$; $1/3 - 23/73 = 4/219 = 0.01826$; $0.0184 \times 4 = 0.0736$ (binding point $\eta \ge 0.074$); $1/0.0184 = 54.3$.
- Resolved constant: $0.75 \times 0.416 \times 0.6079 \times 2 \times 0.663 = 0.2516 \approx 0.26$; remainder $0.75 \times 0.44^3 = 0.064 \approx 0.06$; exponent $5/12 - (1/3 + \eta)/4 = 1/3 - \eta/4$.
- Passage count $(3/\pi^2)(1.31)(3/4) = 0.299$; random-regime sizes $g' \approx mN^{1/3}$, $k\sqrt{g''} \approx N^{1/4}$.
- Block tables of 4.8 and the narrow-sum table of 7.5 match the manuscripts entry by entry; $0.42 - 213.9 + 203.0 = -10.48$.
- Section 7.4 figures ($0.277$, $0.329$, $1.43$, $0.79$, $0.2K_0$, small-$R$ shares, $0.19K_0$, $0.67K_0$, $(K_0/h)^{0.8}$, $0.245, 0.186, 0.141, 0.114$) are the corrected ones of 235, except B1 below.

## A. Mathematics

**A1 (the exceptional set is not negligible on the Farey range; the serious finding).** Section 2.3 bounds the exceptional set by $|E_X(N)| \ll X^3/N + WXN^{-\delta(\eta) + \varepsilon}$ and calls its relative size $N^{5\eta/2 - \delta(\eta) + \varepsilon}$ "negligible in the range of Theorem K". With $\delta(\eta) = 1/21 + 4\eta/7$ the exponent $5\eta/2 - \delta(\eta)$ is negative only for $\eta < (1/21)/(27/14) = 14/567 = 0.0247$, and it is below the saving $-\delta' = -(1/45 - 3\eta/5)$ only for $93\eta/70 < 24/945$, i.e. $\eta < 0.0191 \approx 1/52$. On $0.019 \le \eta < 1/27$ the crude bound does not give the stated error, and on $0.0247 \le \eta < 1/27$ it does not even give $o(N^{1/3})$. The Farey route (Section 4, and Section 7.6 of THEOREM_K) never mentions the exceptional set; the sentence in THEOREM_K Section 3 ("below $Y^{-\delta'}$ in both ranges") was written for the two discrepancy ranges $\eta < 1/51$ and was not re-checked for $1/27$. The same gap affects Theorem R on every block (at $\eta = 1/6$ the crude relative bound is $N^{0.27}$). The only control of the exceptional set that reaches the whole band is Section 3.5 (divisor ties), labelled *derived; checked*, not proved. Note for the K and N manuscripts: the same statement needs the same fix there (one sentence, out of scope here). A possible route to a proof, not written anywhere: with the window $K_0$ of Lemma 3.4 the Taylor remainder is at most $K_0^3N/x^4 = (3/2)/x$, so a floor at $x + k$ flips only when $(N \bmod (x + k)) \in \{0, 1, x + k - 1\}$, i.e. $x + k$ divides $N$, $N - 1$ or $N + 1$, which gives at most $(2K_0 + 1)(d(N) + d(N - 1) + d(N + 1))$ exceptional $x$ per block; what is missing is the justification that the exact heights at offsets $K_0 < |k| \le R$ never decide the vertex status.

Section 2.3, Old:
```
$\delta(\eta) = \tfrac1{21} + \tfrac{4\eta}7$ the discrepancy saving of Section 4.6; relative to the block mean $\asymp N^{1/3}$ this is $N^{5\eta/2 - \delta(\eta) + \varepsilon} + N^{3\eta - 1/3}$, negligible in the range of Theorem K.
```
New:
```
$\delta(\eta) = \tfrac1{21} + \tfrac{4\eta}7$ the discrepancy saving of Section 4.6; relative to the block mean $\asymp N^{1/3}$ this is $N^{5\eta/2 - \delta(\eta) + \varepsilon} + N^{3\eta - 1/3}$. The first term is below the saving $N^{-\delta'}$ of Theorem K only for $\eta < 0.019$ and below $1$ only for $\eta < 14/567 = 0.0247$. On the rest of the Farey range, and on every block of Theorem R, the exceptional set is controlled by the divisor-tie statement of Section 3.5, which is derived and checked numerically but not proved; Theorem K for $0.019 \le \eta < 1/27$ and Theorem R are stated modulo that statement as well.
```

Section 2.3, Old:
```
The exact form of the exceptional set is given in Section 3.5: it consists of divisor ties.
```
New:
```
Section 3.5 identifies the exceptional set, for the window $K_0$ of Lemma 3.4, with divisor ties (derived and checked; not proved).
```

**A2 (Theorem K and Theorem R list their inputs incompletely; follows from A1 and from Section 7.1's "$+ d(N)$").**

Section 1.2, Old:
```
The proof uses two recalled inputs: the exponent pair $(1/6, 2/3)$ with its derivative conditions, and Vaaler's majorant and minorant.
```
New:
```
The proof uses two recalled inputs: the exponent pair $(1/6, 2/3)$ with its derivative conditions, and Vaaler's majorant and minorant; for $\eta \ge 0.019$ it also uses the divisor-tie description of the exceptional set (Section 3.5, derived), see Lemma 2.2.
```

Section 1.2, Old:
```
The error bound uses Huxley's lattice-point theorem (2003; the exponent $131/416$) and, on the top block only, a computed lemma on the running mean of the Farey envelope (Lemma E, Section 6.4).
```
New:
```
The error bound uses Huxley's lattice-point theorem (2003; the exponent $131/416$), the divisor-tie description of the exceptional set (Section 3.5, derived), and, on the top block only, a computed lemma on the running mean of the Farey envelope (Lemma E, Section 6.4).
```

Section 7.1, Old:
```
Theorem 6.4 bounds $S$, Proposition 5.1 the marginal part, Proposition 6.3 $C_{\rm res}$; adding the divisor ties of Section 3.5 gives
```
New:
```
Theorem 6.4 bounds $S$, Proposition 5.1 the marginal part, Proposition 6.3 $C_{\rm res}$; adding the divisor ties of Section 3.5 (derived), which replace the exceptional set of Lemma 2.2 on these blocks, gives
```

Section 7.1, Old:
```
(Huxley's saving binds for $\eta \ge 0.074$, the resolved bound below). This proves Theorem R. $\square$
```
New:
```
(Huxley's saving binds for $\eta \ge 0.074$, the resolved bound below). This proves Theorem R, modulo Huxley's theorem, Section 3.5 and, on the top block, Lemma E. $\square$
```

**A3 (the bottom-block exponent $1/21$ is stated but not derived in the paper).** The $1/21$ comes from Bound B of the discrepancy route with $O(1)$ linear pieces (THEOREM_K, Corollary and 7.4); the paper's Remark 4.6 presents only Bound A ($1/42$). The Farey route, which the paper does derive, gives $1/45$ at $\eta = 0$.

Section 1.2, Old:
```
At the bottom block ($\eta = 0$) the error is $O(N^{1/3 - 1/21 + \varepsilon})$ and the main term
```
New:
```
At the bottom block ($\eta = 0$) the Farey route gives the relative error $O(N^{-1/45 + \varepsilon})$, and the discrepancy route with $O(1)$ linear pieces (Remark 4.6) gives $O(N^{1/3 - 1/21 + \varepsilon})$; the main term
```

Section 4.6, Old:
```
The two savings cross at $\eta = 1/387$: below it the discrepancy route is sharper.
```
New:
```
The two savings cross at $\eta = 1/387$: below it the discrepancy route is sharper. A second assembly treats each linear piece of $a$ separately (on a piece of slope $k$ the region is axis-parallel in the coordinates $(\alpha - k\beta', \beta')$) and pays the number $P$ of pieces instead of $\sqrt{\mathrm{Var}(a)}$: with the shifted Weyl sums $\sum_xe(hN/x + (h' - hk)N/x^2)$, which obey the same bound, it gives the error $PXN^{-\delta(\eta) + \varepsilon}$; at the bottom block $P = O(1)$ and the error is $O(N^{1/3 - 1/21 + \varepsilon})$, while for $\eta > 0$ the count $P \asymp \gamma^{-2/3}$ makes it no better than Bound A.
```

**A4 (passage half-length: the formula given implies $0.66$, the number written is $0.44$).** $(T_0 - k^2\gamma)/(2k\gamma) \approx 0.655\,\gamma^{-2/3}/k$ for small $k$; the measured and used value $0.44\,\gamma^{-2/3}/k$ (hence $k_1 = 0.44\gamma^{-1/6}$, $|I| \approx 0.88\gamma^{-2/3}/k$) is the minimiser cell, which is narrower than the base of the triangle $E_{k,j}$. The source (THEOREM_N 3.1) carries the same loose "$\approx$".

Section 6.1, Old:
```
at level $K_0$, of half-width $(T_0 - k^2\gamma)/k$; since $d(N/x^2)/dx = -2\gamma$, it has half-length $\approx 0.44\,\gamma^{-2/3}/k$ in $x$ and $|I| \approx 0.88\,\gamma^{-2/3}/k$ points.
```
New:
```
at level $K_0$, of half-width at most $(T_0 - k^2\gamma)/k$ (the set where $k$ beats every other denominator is narrower than the base of the triangle $E_{k,j}$); since $d(N/x^2)/dx = -2\gamma$, its half-length in $x$ is at most $0.66\,\gamma^{-2/3}/k$ and is $\approx 0.44\,\gamma^{-2/3}/k$ in practice (computed), so $|I| \approx 0.88\,\gamma^{-2/3}/k$ points.
```

**A5 (Theorem N's weights: the sets $I$ are not runs of consecutive integers).** Section 6.1 says $5$–$10$ % of passages are two or three disjoint runs.

Section 1.2, Old:
```
over explicit sets $I$ of $\approx 0.88\,\gamma^{-2/3}/k$ consecutive integers.
```
New:
```
over explicit sets $I$ of $\approx 0.88\,\gamma^{-2/3}/k$ integers, each a union of at most three runs (Section 6.1).
```

**A6 (the discrepancy route does not need the vertex law once Theorem 3.2 is available).** Proposition 3.5's first equality identifies $\mathbb E\,\Phi = \rho_W(\gamma)$ exactly; the "vertex law in affine-invariant form" is an input of the companion manuscript that the paper does not state.

Section 4.6, Old:
```
its main term is $X\rho(\gamma)$ with $\rho$ identified through the vertex law in affine-invariant form.
```
New:
```
its main term is $X\rho(\gamma)$ with $\rho$ the exact integral of Proposition 3.5.
```

## B. Numbers

**B1 (a pre-correction figure survives).** Section 235 corrected the box total at $\varepsilon = 0.25$ from $0.70K_0$ to $0.67K_0$ (spurious $1/(2\pi h)$ at $R = 0$ in the first run) but did not recompute the $\varepsilon = 0.10$ total; the paper's $1.13K_0$ is the uncorrected value of 234. Also $2.4\ln 4 = 3.33$ against $0.67$ is a factor $5$, not $3$–$4$.

Section 7.4, Old:
```
The box total $\sum_{h \le N}\sum_R|w(h, R)|$ is $0.67K_0$ at $\varepsilon = 0.25$ and $1.13K_0$ at $\varepsilon = 0.10$, the same at both $\gamma$, confirming $\|w\|_1 \asymp K_0$ with a constant $3$–$4$ times below $2.4K_0\ln(1/\varepsilon)$.
```
New:
```
The box total $\sum_{h \le N}\sum_R|w(h, R)|$ is $0.67K_0$ at $\varepsilon = 0.25$, the same at both $\gamma$, confirming $\|w\|_1 \asymp K_0$ with a constant five times below $2.4K_0\ln(1/\varepsilon)$.
```
(If the $\varepsilon = 0.10$ figure is wanted, rerun `hprof.py` with the $R = 0$ fix of `ref_fft3.py`.)

**B2 (wrong cross-reference).** The $0.6925481$ quadrature is h145's inclusion–exclusion over the Farey structure, not the measures of Section 4.2, and there is no quadrature in Section 4.3.

Section 3.4, Old:
```
the inclusion–exclusion quadrature of Section 4.3 gives $0.6925481$
```
New:
```
an inclusion–exclusion quadrature over the Farey structure of $m$ gives $0.6925481$
```

## C. Overclaims in prose

**C1 (the almost-every law is presented as known; it is ours and unpublished).** THEOREM_K Section 9: "The almost-every constant $c' = 0.692543094$ with $I = 2.712521697793$ is ours." The paper's abstract and 1.1 say "It is known that ... for almost every $N$" and "was known at almost every $N$ only" without attribution. Also the order statement of Balog and Bárány is for the full hull of $\{xy \ge N\}$, not for the band count $V(N)$ as defined one sentence earlier.

Abstract, Old:
```
It is known that $V(N)$ has order $N^{1/3}\log N$, and that $V(N) \sim c'N^{1/3}\ln(N^{1/6})$ for almost every $N$ with an explicit constant $c' = 0.692543\ldots$.
```
New:
```
The full integer hull of $\{xy \ge N\}$ is known to have order $N^{1/3}\log N$ vertices (Balog and Bárány, 2026); in a companion manuscript [ref] we showed $V(N) \sim c'N^{1/3}\ln(N^{1/6})$ for almost every $N$ with an explicit constant $c' = 0.692543\ldots$.
```

Section 1.1, Old:
```
For the hyperbola, an asymptotic with a constant was known at almost every $N$ only. Writing $\gamma_x = N/x^3$, the *vertex law* states
```
New:
```
For the hyperbola, an asymptotic with a constant is available at almost every $N$ only, from the companion manuscript [ref]. Writing $\gamma_x = N/x^3$, the *vertex law* proved there states
```

**C2 (a literature search that was not done).** THEOREM_K Section 9: "The closed form ... and the integral for $c'$ have not been searched for in print; that search is open."

Section 1.3, Old:
```
are elementary and, as far as we have searched, not in print.
```
New:
```
are elementary; we have not found them in print, but we have not searched for them systematically.
```

**C3 (blanket two-codes claim).** Theorem 6.4's numerics (`check_S.py`), the narrow-sum table of 7.5 (h180) and Lemma E's measured constants rest on one code each in the sources.

Section 1.4, Old:
```
All numerical statements were reproduced by at least two independent codes unless said otherwise.
```
New:
```
Where a numerical statement was reproduced by a second independent code this is said; the others rest on one code.
```

**C4 (the identification of $c'$ has a second input).** THEOREM_K status table: proved (h154, refereed h156) "modulo the routine assembly of the vertex manuscript restricted to one arc and the recalled horocycle equidistribution".

Section 3.4, Old:
```
**Proposition 3.5 (proved in the model; the identification with $c'$ proved modulo horocycle equidistribution).**
```
New:
```
**Proposition 3.5 (proved in the model; the identification with $c'$ proved modulo horocycle equidistribution and the assembly of the almost-every law in the companion manuscript [ref]).**
```

Appendix A, Old:
```
| $c'$ | $0.692543094$ | $2^{4/3}I/\pi^2$; $\lim\gamma^{-1/3}\rho(\gamma)$ | proved modulo horocycle equidistribution; five decimals numerically |
```
New:
```
| $c'$ | $0.692543094$ | $2^{4/3}I/\pi^2$; $\lim\gamma^{-1/3}\rho(\gamma)$ | proved modulo horocycle equidistribution and the companion's assembly; five decimals numerically |
```

**C5 (Huxley's general-class form is recalled, confidence $0.9$).** THEOREM_N Section 2: "the general-class form is recalled with confidence $0.9$ by the referee h170". The paper states the form as fact. Suggested wording for the paper, and an OUTLINE item "check the statement of the sawtooth-sum bound in Huxley 2003 (and Chapter 18 of the 1996 book) before submission; the $23/73$ fallback is certain".

Section 5.2, Old:
```
with $TM = N$ here; it is exactly the one sawtooth sum per block with unit weights that (5.1) produces.
```
New:
```
with $TM = N$ here; we use it as a bound for one sawtooth sum per block with unit weights, which is how (5.1) produces it, and the divisor-problem exponent $23/73$ of papers I–II suffices for every statement below.
```

**C6 (the abstract calls Theorem R exact and names no input).**

Abstract, Old:
```
For the remaining blocks we prove an exact reduction:
```
New:
```
For the remaining blocks we prove a reduction, modulo Huxley's lattice-point theorem and, on the top block, one computed lemma:
```

**C7 (the Fourier form of the narrow sum is derived only for $\eta > 1/12$; the abstract states it for all blocks).** Section 7.2 says so; the abstract's "a single explicit exponential sum ... with phases ... and additive-character weights" should be hedged.

Abstract, Old:
```
a single explicit exponential sum over Farey points of denominator $k \le 1.14\,XN^{-1/3}$ with phases $2m\sqrt{N(nk + j)/k}$ and additive-character weights.
```
New:
```
an explicit sum over Farey cell passages of denominator $k \le 1.14\,XN^{-1/3}$, whose Fourier form (written out with its error for $X > N^{5/12}$) is a single exponential sum with phases $2m\sqrt{N(nk + j)/k}$ and additive-character weights.
```

## D. Process leaks

**D1.** Section 3.2, Old:
```
The earlier guess $|k^{\ast}| \le \gamma^{-1/3} + 1$ is false
```
New:
```
The natural guess $|k^{\ast}| \le \gamma^{-1/3} + 1$ is false
```

**D2.** Section 6.3, Old:
```
An earlier claim that the trivial bound over Fresnel bumps gives $o(\mu)$ on the whole band was refuted by registered tests: the $k = 1$ cell carries
```
New:
```
The trivial bound over the Fresnel bumps does not give $o(\mu)$ on the whole band: in registered tests the $k = 1$ cell carries
```

**D3.** Section 7.4, Old:
```
(Computed under a registered prediction, which failed in the direction stated; the figures here are the refereed ones.)
```
New:
```
(Computed under a registered prediction, which failed in the direction stated; the figures are those after the correction of a normalisation error at $R = 0$ in the first run.)
```

## E. LaTeX hygiene

**E1 (`\|` inside table cells).** GitHub's table parser reads `\|` as an escaped pipe before the math is rendered, so the norm bars come out as single bars or break the row. Three cells in Appendix A.

Old:
```
| $\|C_2\|_2^2$ | $0.02151\,\gamma^{1/3}$ | pairs $+ 6$ triples | computed |
```
New:
```
| $\lVert C_2\rVert_2^2$ | $0.02151\,\gamma^{1/3}$ | pairs $+ 6$ triples | computed |
```
Old:
```
| $\|\hat\Phi_h\|_{\ell^1}$ | $0.277$ ($\gamma = 10^{-6}$), $0.329$ ($10^{-4}$) | per-harmonic Fourier mass | computed |
```
New:
```
| $\lVert\hat\Phi_h\rVert_{\ell^1}$ | $0.277$ ($\gamma = 10^{-6}$), $0.329$ ($10^{-4}$) | per-harmonic Fourier mass | computed |
```
Old:
```
| wall ratio | $0.2K_0$ | $\|\hat\Phi_h\|_{\ell^1}/\|\Phi_h\|_\infty$ | computed |
```
New:
```
| wall ratio | $0.2K_0$ | $\lVert\hat\Phi_h\rVert_{\ell^1}/\lVert\Phi_h\rVert_\infty$ | computed |
```

No Unicode math, no emphasis touching `$`, no `^*` (all `^{\ast}`), `\mid`/`\lvert` used in the other tables.

## F. Structure (checks, no separate edit)

- Abstract honesty: fixed by C1, C6, C7; after those edits it states what is proved modulo named inputs and what is open.
- Open problems 1–8 match THEOREM_N 6.4 (items 1–6) and THEOREM_K 10 (items 2, 5, 7). Item 6's closing sentence agrees with 235.
- Theorem statements: K matches the Farey-range row of THEOREM_K; R and N match THEOREM_N Section 0 (with the A2 label fix).
- The OUTLINE should add: (i) the exceptional-set gap of A1 as the first item a referee of the paper will raise; (ii) the Huxley statement check of C5; (iii) the literature search of C2; (iv) the companion reference for the almost-every law and the $c'$ identification (C1, C4).
