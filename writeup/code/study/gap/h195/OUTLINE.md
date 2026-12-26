# Outline of PAPER.md

Working title: The vertices of the integer hull under a hyperbola: the exact constant at every $N$ on part of the range, and a reduction of the rest to one exponential sum.

Sources: `THEOREM_K_26DEC.md` (Sections 0–10, Addenda 1–4), `THEOREM_N_26DEC.md` (Sections 0–7), and the cited sections 226, 228, 234, 235 of the research log. Every number in the paper is copied from one of these; none is new.

| Paper section | Content | Source |
|---|---|---|
| 1 Introduction | the hull, the band, the count $V(N)$, the almost-every law with $c' = 0.692543$, prior art (order $N^{1/3}\log N$ only), statement of Theorems K, R, N, what is new | K §0, §9; N §0, §7 |
| 2 Setting and locality | points $b^+(x)$, band, local parameters $\alpha, \beta', \gamma$, radius $R$, window $W$; Lemma A (edge length), Lemma 1 (parametrisation), Lemma E1 = paper Lemma 2.3 (the exceptional set is a divisor set; proved h199, refereed h200), $\Phi$ on the torus | K §1–3; log 240–241 |
| 3 The boundary function | Lemma I (one interval), Theorem 1 (exact formula), Corollary 2 (deciding offset), Lemma D (Minkowski), the density integral $\rho(\gamma)$ and the constant $c'$, divisor ties as a remark on fine structure | K §4–5; log 228, 240 |
| 4 Theorem K | Farey route: Lemmas F1–F3, the measures, band-limited approximation (Vaaler, Lemma L), exponential sums in three ranges, the range $\eta < 1/27$; the discrepancy route and its ranges $2/135$, $1/51$ as a remark; the ceiling $4/9$ | K §6–7, Addenda 2–3 |
| 5 The three-term identity and the marginal part | $L_x = (1-a) + \psi(Y/x) - \psi(Y/x - a)$; Huxley's theorem gives $Y^{131/416+\varepsilon}$; why exponent pairs do not | N §1–2 |
| 6 Farey cell passages | Definition of passages, counts, local law with the Voronoi phase $c_0 = \{2\sqrt{YL}\}$, Fresnel closed form, resolved part $0.26Y^{5/12}X^{-1/4}$, Theorem S for the smooth-cell piece with Lemma E | N §3, §5 |
| 7 Theorem R and the narrow sum | assembly of Theorem R, Theorem N stated, the random regime, why each standard method stops, the $L^1$ wall ($K_0$ factor, ratio $0.2K_0$) and the elementary hit-window form, numerical evidence incl. the structured-$Y$ test | N §4, §6; K §7.6.6; log 226, 234, 235 |
| 8 Open problems | Theorem N; Lemma E; truncation bookkeeping for all $\eta$; piece count constant; Theorem N for most $k$; prior art for short square-root sums; a pair-independent range | N §6.4; K §10 |
| Appendix A | constants table | both |
| Appendix B | supplementary scripts by name and purpose | both |

Labelling convention carried into the paper: *proved*, *proved modulo (named input)*, *derived*, *computed*, *registered*, *open*. Recalled inputs are named at each use: the exponent pair $(1/6, 2/3)$, Vaaler's construction, Huxley's lattice-point theorem (2003; fallback $23/73$), Minkowski's theorem, the Davenport–Schinzel bound, horocycle equidistribution.
