# gapH95: referee of h89 (Theorem I, integer radii of the disc) and h92 (Diophantine dichotomy), loops 669-672

Scripts (own code): `dichotomy.py` (Lemma 1, standard glue, Lemma 2 on 400 random directions x 288 modes, mpmath 60 digits), `hull95.py` (full monotone-chain hull, top and bottom chains, no vertex-count shortcut), `model95.py` (own implementation of the line model from its definition; class sums by mode cutoff K), `seeds.py`, `cell.py`. Outputs `*.json`.

## Verdicts

| statement | verdict |
|---|---|
| h92 Lemma 1 (N^2 = -1 mod n; N is the standard glue) | holds |
| h92 Lemma 2 (exact dichotomy) | holds |
| h92 Theorem 1 (per-direction discrepancy << sqrt(t log H / H)) | holds modulo the ETK form, as stated |
| h92 Corollary (non-frozen class of Theorem I unconditional for H >= R^(1/3+eps)) | holds after the mode-cutoff lemma (finding 4) |
| h89 Theorem I with Delta(R, H) | holds after fixes (findings 1-3) |
| h89 registered clauses A-C | pass, but the model value carries an unstated sampling error (finding 2) |

## Findings

1. **Wrong (text, h89 section 2 and the docstring of deficit_model.py).** The formula reads Delta = R^(-2/3)[4 + sum_frozen(...)] and the text says "the +4 accounts for the four axis edges lost and eight near-axis edges gained". The code uses axis = -4 mean(r^(-2/3)) = -0.00185 (json field `axis`), and the eight near-axis edges (1, +-floor(sqrt(2r))) are inside the model's direction set (min(|q|,|p'|) <= 3 up to t <= sqrt(2(R+H)) + 3), so they are already in the class sums. With +4 the derived value would be -0.0151, not the reported -0.0188. Replacement: "Delta(R, H) = -4 R^(-2/3) + sum over Pythagorean and frozen v of (Ebar_v^orbit - Ebar_v^unif), where Ebar are the r^(-2/3)-weighted window averages; the -4 is the four axis edges (t = 1) present at real radii and absent at integer radii (the point lies on the circle)."

2. **Gap (h89 section 3, clause B and clause A).** The "exact model" Delta_model = -0.020027 is not a deterministic number: its real-radius reference is the model evaluated on 600 random radii (seed 7). My implementation reproduces -0.020027 exactly with seed 7 and gives -0.018495 (seed 1) and -0.016822 (seed 95): sampling sd about 0.0016. Clause B's "1.3 se" uses the hull se only; the combined se is about 0.0031 and the hull (-0.01659 +- 0.0027) sits 0.6 se from the three-seed mean -0.0185. Clause A's "generic class unbiased, 0.00006" is at noise level: the generic-class difference is +0.00006, -0.0005, -0.0016 across the seeds. Replacement: "Delta_model = -0.0185 +- 0.0016 (three random references); generic class |bias| < 0.002 (consistent with 0 at +-0.001)". Better: use the exact (phi, theta)-uniform average per direction as the real-radius reference, which removes the noise.

3. **Unclear, partly wrong (h89 section 4: "frozen fraction (log T)^2/T").** With the census as coded (|k1|, k2 <= 16) 38260 of 67736 directions (56 %) are frozen; with cutoff 2, 4, 8: 8168, 14120, 23432. The deficit sits in the small modes: frozen-class difference -0.0200, -0.0212, -0.0226, -0.0222 for K = 2, 4, 8, 16 and non-frozen difference -0.0016, -0.0004, +0.0010, +0.0006 (noise level) for the same K. So the split is robust to the cutoff for K >= 2, but "fraction (log T)^2/T" does not describe the census. Replacement: "the frozen class depends on the mode cutoff K (12 % at K = 2, 56 % at K = 16 for R = 1e5); the deficit is carried by the modes with |k| <= 4, and the class difference is stable in K (table)".

4. **Gap, minor, fix available (h92 Theorem 1 -> Corollary).** Theorem 1 assumes v non-frozen for every |k|_inf <= Q with Q = sqrt(H/(t log H)) -> infinity, while Theorem I's census uses a fixed K. A direction frozen first at a mode |k| > K lies on lines k1 x + k2 y = const spaced 1/|k| apart, which have box discrepancy <= C/|k| on the torus, so its orbit average differs from the uniform one by O(1/|k|) (Koksma-Hlawka with the line measure; proved). The number of directions in a cell frozen first at mode k is heuristically << |cell|/(|k1| t) (M_v(k) ~ k1^2 n a perfect square), giving a total O(|cell| / t) for the modes beyond K: this count is not proved. Replacement for the Corollary: "non-frozen class (all modes) unconditional; the directions frozen first at a mode |k| > K contribute O(1/|k|) each, in total o(1) relative once the count of such directions is bounded (computed: the class difference is stable in K, finding 3)".

5. **Fine (Lemma 1).** p' invertible mod n since gcd(p', n) = gcd(p', q^2) = 1. The model's N = q p'^(-1) mod n equals the standard glue position (a q + b p') mod n with a p' - b q = 1 (proof: multiply by p' and use p'^2 = -q^2 mod n); 0 failures on 400 directions; N^2 + 1 = 0 mod n, 0 failures.

6. **Fine (Lemma 2).** ||A/sqrt n - j|| = |D|/(sqrt n |A + j sqrt n|) with |j sqrt n| <= |A| + sqrt(n)/2; D = -k2^2 + m n; m = 0 is exactly h89's frozen condition; m != 0 gives |D| >= n - k2^2; |A| < (|k1| + |k2|) n gives the bound (1 - k2^2/n)/((2K) t + 1). On 115200 direction-mode pairs (n up to 1.8e5, |k|_inf <= 8): formula exact to 1e-40, no D with 0 < |D + k2^2| < n, no bound violation, minimum ratio 1.0006 (h92: 1.0011); 352 frozen pairs.

7. **Fine (Theorem 1 bookkeeping).** ETK on T^2: D_H << 1/Q + sum_{0<|k|_inf<=Q} r(k)^(-1) min(1, 1/(2H||k.alpha||)); with ||k.alpha|| >= 1/((4K+1)t) the k-sum is << (t/H) sum K/r(k) << t Q log Q / H; Q = sqrt(H/(t log H)) gives sqrt(t log H/H) up to a log factor; admissible for Q <= t/sqrt 2 (k2^2 <= n/2). The shear (x, y) -> (x, y - s x) is measure preserving; the edge indicator has piecewise smooth discontinuities (h46). Direction cutoff t <= eta^(-1) R^(1/3): the bound tends to 0 iff H >> t log H, i.e. H >= R^(1/3+eps). Correct.

8. **Fine (cell numerics reproduced).** n in [2000, 2300]: 142 directions, 58 frozen for |k|_inf <= 6; small values ||k.alpha|| < 1/600 for modes (1,0), (0,1), (1,1), (1,-1): 0, 5, 2, 5, all frozen (uniform expectation 0.47 each).

9. **Fine (hull, own code).** R = 1e5: 100 integer radii 3.43201 +- 0.00531, 100 random real radii 3.45154 +- 0.00481, Delta = -0.0195 +- 0.0072; h89's 600-radius values 3.43546 +- 0.0019 and 3.45205 +- 0.0019 are within 0.6 and 0.1 se.

10. **Fine (other).** Multiple relations: 5024 directions with two independent resonances (rational Kronecker point, finite orbit); the exact model handles them, the derived line form uses the first relation (pinned_act 1.41137 vs pinned_der 1.41147). The derived-vs-exact gap of 6 % (-0.0188 vs -0.0200) shares the same random reference, so it is a real modelling gap, not noise. The unfreezing period 2jn/k2^2 with j ~ |k1| t is of order n^(3/2) ~ R for small modes: "Delta vanishes only for H >> R" is right. No 'proved' label is wrong beyond findings 1-4; Theorem I's own labels (derived + registered, conditional) are honest.

Clock: 18:45 UTC, 25 December 2026.
