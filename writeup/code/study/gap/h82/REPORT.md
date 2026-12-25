# Referee of h80/PROOF.md (Corollary G, row tail) — gapH82, loops 611–613

Own instrumentation: `winpar.c` (copy of h67 with two additions: the `NEXT` line prints the total vertex count `evert` and the pair-count walks' own counters `pcv/pcs/pco/pcn`), `rows82.py` (50 starts at 1e9, 20 at 1e12, 6 at 1e14; `rows82_out.json`), `area.py`.

## Findings

**1. WRONG (Lemma T1, last sentence): "the pair-count cost of the s > R rows is not hull-walk cost".** `pair_cnt` calls `T(Y, r1, r2)`, which computes Σ Y/r² by two hull walks (`hull_count`, KIND 1 over r ∈ [x^{1/4}, (2x)^{1/3}] and KIND 2 over the inverse branch up to x^{1/3}/1.59). It runs once per window (plus the bisection) whether or not a big row exists, and its vertices land in the global `EVERT`. Measured per window: 520, 3630, 12550 vertices at 1e9, 1e12, 1e14 (exponent 0.28, 0.27), i.e. 6.6 %, 3.1 %, 1.9 % of all hull vertices of a run (eseg share 5.8, 2.7, 1.6 %; ops share 5.9, 2.7, 1.6 %). The κ^{1/3} law for the curve Y/r² gives ≍ Y^{1/4} vertices for the KIND-1 walk and ≍ Y^{2/9} for KIND 2 (derived in `REPORT.md` of this folder below), so the share is ≍ x^{-1/12}: o(1), deterministic, but part of h67's "C overhead 1.10". Replacement: "The pair count is itself computed by two hull walks per window (the sums Σ Y/r²), with ≍ x^{1/4} vertices (measured 520–12550 per window at 1e9–1e14, 6.6 → 1.9 % of the run's vertices); this is o(x^{1/3}) deterministically and is absorbed in the o(1) of Corollary G, which counts all hull vertices of the run." In section 104/h67 the overhead 1.104 at 1e12 contains 0.031 of pair-count walks.

**2. FINE (Lemma T3 charging), with a slack factor.** For s > 8 every row's two calls are at (N, N−1): 104 of 104 pairs adjacent in my runs (for s ≤ 8 the calls are at ⌊x/s²⌋, ⌊p/s²⌋, which may differ by more; T1 states this correctly, T3 needs only s > S ≥ 8). Windows partition the gap and gaps are disjoint, so Σ_p C_S(p) = Σ_{(s,m)} (V(m) + V(m−1)) exactly; the factor 2 in the proof is unnecessary slack (harmless). Suggest "≤ Σ" without the 2, or say the 2 is slack. BHP is avoidable: drop the last prime of the window (one prime), then every charged m lies in (Y/s², (Y+H)/s²].

**3. UNCLEAR → FINE (Theorem 5.1 uniformity).** Theorem 5.1 as stated has an unquantified o(1). The proof needs only an upper bound 2c′(Y′)^{1/3} ln Y′ per integer, uniformly for all scales Y′ = Y/s² ≥ Y^{2−2θ}(ln Y)² and all interval lengths |I_s| ≥ √Y′ · ln Y. h59 section 1 gives the mean's error as a discrepancy ≪ q/(h_v H) + Y^{-1/3} + 1/H_Y, a function of (H/√Y, Y) only, decreasing in both: that is the uniformity needed. Add one sentence: "Theorem 5.1's o(1) depends only on H_Y/√Y_0 and Y_0 (h59 §1), so the bound holds uniformly over the rows."

**4. FINE (Andrews).** Chain above the hyperbola (segment between two points above a convex curve stays above it), chord above the chain, so the polygon lies between chord and curve; the chord joins points offset by ≤ 1 in y, adding ≤ √N to the area, negligible. Area check (`area.py`): actual chord–curve area / (0.198 N^{7/6}) = 0.49, 0.68, 0.82, 0.90, 0.95 at N = 1e8…1e16 ✓. Andrews 1963 (strictly convex lattice polygon with v vertices has area ≥ c₀v³; d-dim version v^{(d+1)/(d−1)}) is stated correctly; the extremal constant is c₀ ≈ 1/54 (Bárány–Tokushige 2004, recalled, medium), against the measured V³/area ≤ 1.86 ✓. Exponent 7/18 ✓.

**5. GAP (minor, Lemma T4, θ′).** θ′ = (θ ln Y − 2 ln s)/(ln Y − 2 ln s) depends on Y; Theorem P is stated for fixed θ. Fix without uniformity in θ: fix θ″ ∈ (7/12, θ); for s ≤ ln Y and Y large the m-window of length H/s² = (Y′)^{θ′} exceeds (Y′)^{θ″}; cover it by ≤ (Y′)^{θ′−θ″} + 1 windows of length (Y′)^{θ″} and apply Theorem P (at θ″) to each: the exceptional fraction stays ≪ β. Replacement: "apply Theorem P with a fixed θ″ ∈ (7/12, θ) to a cover of the m-window by windows of length (Y/s²)^{θ″}".

**6. FINE (gap clause)** Σ g_p ≤ H + g_max gives #{g_p > (ln Y)²} ≤ H/(ln Y)² = o(H/ln Y); (ln Y)² ≪ Δ′ = (Y/s²)^{1/4} ✓. Also needed for the s = 1 sentence, as the proof remarks.

**7. FINE.** No use of the boundary law B in the vertex-form argument; the step form stays derived.

**8. FINE.** Exponents: Σ_{s>S} s^{-8/3} ≍ S^{-5/3}; with S = ln Y the tail is ≪ H Y^{1/3} (ln Y)^{-2/3}, divided by H/ln Y primes gives Y^{1/3}(ln Y)^{1/3} = o(μ) ✓; s₁ < s ≤ R needs θ > 17/32 ✓; +1 term needs θ > 1/9 ✓. Manuscript paragraph matches.

## Numerics (c): row shares, own sample
Share of D_half vertices from rows s > 8: 1.4 % (1e9, 50 starts), 2.7 % (1e12, 20), 3.1 % (1e14, 6); from s > 100: 0.008 %, 0.05 %, 0.08 %. Same order as h80's 1.9/2.0/2.6 % (different samples). Big rows s > x^{1/4}: 2 located at 1e9 (229 pair counts for 198 queries), none at 1e12, 1e14.

## Derivation for finding 1 (κ^{1/3} law of the T walks)
KIND 1: y = Y/r², r ∈ [Y^{1/4}, (2Y)^{1/3}], steep part: κ ≈ (3/4) r⁵/Y², ds ≈ 2Y r^{-3} dr, κ^{1/3} ds = 2(3/4)^{1/3} Y^{1/3} r^{-4/3} dr; ∫ from Y^{1/4}: ≍ Y^{1/3} Y^{-1/12} = Y^{1/4}. KIND 2: shallow part r ≫ Y^{1/3}: κ ≈ 6Y r^{-4}, ds ≈ dr, ∫ (6Y)^{1/3} r^{-4/3} dr from Y^{1/3} ≍ Y^{2/9}. Measured exponent 0.27–0.28 (finite-size, two walks).

## Verdict
The theorem (vertex form, all rows) stands; one wrong sentence in T1 (pair-count walks are hull walks, ≍ x^{1/4} per window, inside the o(1)), one minor θ′ gap with a two-line fix, one uniformity sentence to add. Clock: 17:58 UTC.
