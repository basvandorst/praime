# h316 — K''' stated with its quantifiers and tested (section 361)

**Verdict (iii): K''' is not a model of T_m.** The mean-square "faithfulness" that
proposed it (§358 item 3a) is a coincidence of normalisations: at the octaves where
r_G/r_T ≈ 1, both sums independently sit on the random-phase floor.

Decisive numbers
- r_E/(r_T + r_Gβ) = 0.9553 ± 0.0095 over 40 octave-rows at five Y (tracking would give ≪1).
- corr(|G_m|², |T_m|²) ≤ 0.22 at every octave with n_m ≥ 16; −0.056/+0.074/+0.027/+0.105.
- Model's mean square is 79.7–99.7 % near-resonant runs (‖mβ_r‖ < 1/L_r, 10.6–20.7 % of runs).
- drift/width = 2.54 m, independent of Y → resonances destroyed for every m ≥ 1.

By-products
- §358's displayed K''' omits the geometric phase e(mθ(L−1)/2); its code has it.
- §355's missing M_0 closed by derivation: M ≥ |N| is free (Prop SC), so the hypothesis
  is needed only for M ≤ |N|.
- ε < 1/6 for K''' + faithfulness ⟹ Theorem N — identical to §356's K'' threshold.
- §358's "r_G(Farey) is scale-free" does not hold past 10^10 (≈20 → ≈33).

Files: kl.py (own per-x implementation, 6/6 published figures exact, element-by-element
equality with h280/passlib.py), valid.py, oct.py (1e8–1e10), big.py (1e11), chk.py
(ε arithmetic, M_0 range, P7), curv.py (resonance mechanism), agg.py, heldout.py.
Registered 20:52:20 UTC; verdict hashed 20:55:03 UTC before the held-out Y was drawn.
Held-out Y = 199652654631 (rng(316), c/x0 = 0.1656). H1–H5 all hold; H1's *content*
expectation was wrong, as recorded in advance.
