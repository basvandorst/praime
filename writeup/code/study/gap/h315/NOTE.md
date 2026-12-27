# h315 — Δ through a kernel representation

**Task.** Turn tonight's kernel machinery (Lemma PC, §354) on Δ = |S₊| − |S₋|, the signed count
Theorem BR reduces bulk repair to. Does Δ have a usable exponential-sum representation, and what
do the known harmonic bounds deliver against Δ's own size?

**Answer.** The representation is exact and verified (Proposition KD), and it buys nothing.

* **Proposition KD.** With δ = 1/M and g the signed window indicator, ĝ(m) = 2i sin²(πm/M)/(πm),
  so Δ = −(4/π) Σ_{m≥1} sin²(πm/M)/m · Im U_m, where U_m = Σ_{t<ℓ} e(m r_t/D).
  Verified symbolically (difference exactly 0, m declared integer) and numerically to 2.5e−32.
  Standard — the Fourier expansion of a window indicator. No novelty claimed; the price is the point.
* **Δ sits below the piece's square-root floor.** |U_m|/√ℓ = 0.922, 0.887, 0.881, 0.917 (held out),
  flat in Y and in m, while |Δ| ≍ √|S| ≍ ℓ^(1/4)/√2. So Δ is smaller than one harmonic by √(M/2),
  and every absolute-value bound overshoots by ≈ 1.47√M ≈ 2.95 ℓ^(1/4).
* **The exact value costs Θ(ℓ) harmonics.** median H_min/ℓ = 0.836, 0.717, 0.668, **0.674** held out
  — flat to 1 % over the last factor 2.6 in ℓ. So the route costs what enumerating the piece costs,
  even granting polylog evaluation of each U_m (derivation-only, not implemented here).
* **Seventh instance of §321's pattern, in a new form**: it dies on cost like the five of §§318/321,
  but *not* by locating S. The shared feature is better stated as "paying Θ(ℓ) to resolve a 1/M
  window", of which enumeration and harmonic resolution are two faces. Offered as a reading.

**Clauses.** P1, P2, P4, P6 hold. **P3 holds in substance, fails by its letter** (I registered strict
monotonicity of the median error, which my own stated reasoning — conditional convergence, Gibbs —
already excluded). **P5 fails**: I registered the exponent of a ratio whose denominator is a median
of small integers whose sampling error I never derived, and the band itself rested on an 8× error in
a constant I thought I had derived (Σ_{m≤M} sin²(πm/M)/m is O(1), not π²/2). **P7 untestable**: no
genuine phase match in the scan. Held out: **H1, H2, H3 all hold**, H2 a content miss (I expected
0.85–0.88, got 0.917).

**Files.** `core.py` (piece, S±, Δ, exact integers), `coef.py` (P2), `main.py` (harmonics, partial
sums, H_min, Erdős–Turán bound), `anal.py` (exponents, clause verdicts), `p7.py`, `heldout.py`;
`coef.json`, `main.json`, `anal.json`, `p7.json`, `heldout.json`.
Registered 20:36:11 UTC 27 Dec 2026; verdict hashed 20:52 UTC before the held-out run.
Held-out Y = 1 856 349 739 (seed 20261227), outside §352's family (g_c/threshold = 35.3).

**Owed.** Polylog evaluability of a single U_m is derivation-only. H_min is grid-resolved to ≈1.9×,
so the flatness of the ratio carries the claim, not its third digit. 2 of 8 held-out pieces never
settle inside H ≤ 4ℓ, so the H_min tail is uncharacterised. The first piece has H_min/ℓ = 2.03 while
being *outside* §352's family — unexplained, one Y.
