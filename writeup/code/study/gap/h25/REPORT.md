# gapH25: the vertex residual sequence of the lower hull of ab = p over the band (loops 329–332)

Setting. p = nextprime(x0); band a in (z, A], z = round(p^0.41), A = floor(sqrt(p+h)); points (a, floor(p/a)+1) (the lattice points just above the hyperbola); exact lower hull by the monotone chain (verts.py). Residual of a point: r = ab − p = a − (p mod a) in [1, a]. Shell rows of the window (p, p+h] = band a with (p mod a) + h >= a = points with r <= h; proved and checked: they are exactly the hull vertices with r <= h (identity_ok at all four x; plain-int recheck check.py). Interior vertices = all but the two band endpoints (which are vertices trivially and carry residuals up to 46 p^(1/3)).

## 1. Scale and law of the residuals (computed; registered P1–P4, P11)

| x0 | interior vertices | c' = V/(p^(1/3) ln(A/z)) | mean r/p^(1/3) | median | q90 | q99 | max | c = 3·mean | KS(triangular, c) | KS(uniform, max) |
|---|---|---|---|---|---|---|---|---|---|---|
| 1e8 | 506 | 0.657 | 0.459 | 0.433 | 0.890 | 1.071 | 1.148 | 1.378 | 0.067 | 0.182 |
| 1e9 | 1248 | 0.669 | 0.412 | 0.379 | 0.813 | 1.050 | 1.156 | 1.237 | 0.041 | 0.223 |
| 1e10 | 3133 | 0.702 | 0.416 | 0.385 | 0.808 | 1.066 | 1.198 | 1.248 | 0.044 | 0.252 |
| 1e11 | 7289 | 0.689 | 0.426 | 0.393 | 0.829 | 1.062 | 1.200 | 1.279 | 0.046 | 0.233 |

- Scale: r_v is of order p^(1/3), independent of a inside the band: mean per ln-a quintile flat within 2–10 % (bins 0–3; e.g. 1e11: 0.424, 0.427, 0.425, 0.432). Derivation (heuristic): the hull direction near a has dx ~ a p^(−1/3) (section 40's block scale), the vertical lattice spacing of lines in that direction is 1/dx, the vertex's vertical offset above the curve is O(1/dx), and r = a · offset ~ a/dx ~ p^(1/3).
- Shape: NOT uniform (KS 0.18–0.25 against U[0, max]). A decreasing density with a hard cap at about 1.2 p^(1/3) (max 1.148, 1.156, 1.198, 1.200). The triangular law (2/c)(1 − r/c) with c = 3·mean fits to KS 0.04–0.07 (c ≈ 1.24–1.28 for x ≥ 1e9). Histogram at 1e11 (bins of 0.11 p^(1/3)): 961, 1056, 1100, 979, 853, 723, 616, 506, 301, 157, 38, 0: a hump around 0.2–0.3 then linear decay to 1.2; the density near 0 is lower than the triangular extrapolation.
- Exact expectation at the origin: E #{v : r_v <= h} = E N(p, h) = sum_{a in band} P((p mod a) >= a − h) = h ln(A/z) for uniform residues, so the vertex-residual density at 0 is 1/c' per unit of p^(1/3) in expectation, and the consistency number 2c'/c (triangular vs exact) is 0.96, 1.08, 1.12, 1.08: the triangular law overstates the density at 0 by about 10 % (P11 passes, band [0.85, 1.20]).

## 2. The fine scale is arithmetic, not a smooth law (computed)

The fraction of vertices with r <= h for h = 20, 100 is N(p, h)/V where N is the near-divisor count of the particular p; its fluctuation from prime to prime is large (check_nd.py, 20 consecutive primes per x0):

| x0 | h ln(A/z) | mean N over 20 primes (h=20 / 100) | sd (h=20 / 100) | N for the registered p |
|---|---|---|---|---|
| 1e8 | 33.2 / 165.8 | 28.0 / 136.9 | 8.3 / 14.3 | 21 / 122 |
| 1e9 | 37.3 / 186.5 | 30.4 / 175.8 | 10.0 / 17.7 | 48 / 193 |
| 1e10 | 41.5 / 207.2 | 43.2 / 212.8 | 19.7 / 34.8 | 36 / 176 |
| 1e11 | 45.6 / 228.0 | 35.9 / 186.4 | 16.1 / 26.2 | 21 / 147 |

So P5 (single-p fraction within 1.3× of the triangular mean law) failed at 1e11 (ratios 0.60 at h = 100, 0.43 at h = 20) for the reason the table shows: the clause compared one p's divisor-type count with a law for the mean; the count sits 1.5 sd below the 20-prime mean. The fine histogram (fine.py) at t = r/p^(1/3) <= 0.02 is erratic for the same reason (ratios to t/c' from 0.13 to 2.5), and settles to 0.8–1.0 from t = 0.1 on. The 20-prime means also run 10–20 % below h ln(A/z) at 1e8, 1e9, 1e11 (the 20 primes are not independent samples: consecutive primes share residues), so the exact constant is not pinned here.

## 3. Dynamics of the vertex sequence (proved identity; rules computed; registered P6–P10)

Along the edge from vertex v = (a, b) with primitive direction (δx, −δy) the residuals are r_j = r_v + j C − j² δx δy, C = b δx − a δy (proved; recursion_exact true at every x). Measured rules:

- Last-point rule: the hull edge runs to the LAST lattice point above the curve on its lattice line: the point after the far vertex has r <= 0. Fraction 0.998, 0.9992, 0.9997, 0.9999 in stats3 (which counts points past the band end); 0 violations inside the band in the plain-integer check at 1e8–1e10. So the vertex sequence is the deterministic system: next vertex = parabola r_v + jC − j² δxδy evaluated at the largest j with value >= 1; then turn.
- Turn rule: the Farey determinant of consecutive primitive directions is ±1 for 76 %, 75 %, 75 %, 73 % of turns, ±2 for 11–12 %, ±3 for 6–8 %, larger for the rest (curvature skips). 88 % of edge directions are best approximations (convergents or intermediate fractions) of the local slope p/a_left² (0.888, 0.879, 0.884, 0.885; P10 passes): the Klein-sail picture holds for the bulk, with 12 % curvature exceptions.
- Cross term C/p^(1/3): mean 1.02–1.09, q10 0.35–0.40, q90 1.77–1.89; curvature term g²δxδy per edge: mean 2.7–3.1 p^(1/3); steps per edge g: 1 for 55–58 % of edges, mean 3.6–4.0.
- Memory: autocorrelation of the residual sequence r_v (interior): lag 1 = 0.222, 0.165, 0.230, 0.211; |ρ| <= 0.035 at lags 2, 3, 5, 10, 20 for x >= 1e9 (1e8: <= 0.09 with n = 506). Indicator r <= 100: lag 1 = 0.074, 0.065, 0.073, 0.014; |ρ| <= 0.04 beyond (P7 passes). Conditional mean of the next residual by quintile of the current one (1e11): 0.364, 0.384, 0.415, 0.450, 0.519: a weak monotone dependence, not a rotation (a rotation r' = r + α mod c would give a shifted identity). Block indicators (blocks of 5 p^(1/6) in a, h = 100): lag-1 0.18, 0.24, 0.07, 0.08, nothing beyond (P9 passes at the low edge).

Conclusion on the mechanism: the vertex residuals form a 1-dependent sequence. The dependence on r_v enters only through the integer part of the parabola's root, and C and the direction change at every turn; the continued-fraction (Klein sail) structure is local to one tangent direction, i.e. to one block of length ~x^(1/6) (section 40's exact-linear blocks of 2.3 x^(1/6)), and across blocks the slopes p/a² have unrelated continued fractions. The Ostrowski / three-distance shortcut (return times of a rotation in O(log) steps) needs a linear recurrence in the position; the vertex map is not one.

## 4. Theorem status

Aimed statement: "r_v/p^(1/3) is asymptotically uniform on [0, c] and the indicator r_v <= h is asymptotically independent across vertices at distance > block length."
- First half: REFUTED. The law is a decreasing density with a cap near 1.2 p^(1/3), close to triangular with c ≈ 1.25 (KS 0.04–0.07), and at the finest scale it is arithmetic (the near-divisor count of the specific p).
- Second half: HOLDS in a stronger form (computed, not proved): independence already from lag 2 on, at every x tested; the only memory is one step (ρ_1 ≈ 0.21–0.23 for the residuals, <= 0.07 for the indicator).

Meaning for the floor: along the hull, shell rows are a 1-dependent point process of density h/(c' p^(1/3)) per vertex, c' ≈ 0.69; between consecutive shell rows there are about 0.7 p^(1/3)/h vertices carrying no exploitable correlation. Any method that reads hull vertices one at a time pays Θ(p^(1/3) ln(A/z)) reads, whatever h, and the only within-block structure (one Klein sail per tangent) leaves x^(1/2)/x^(1/6) = x^(1/3) independent blocks: the floor of sections 38 and 40 restated at the level of the vertex sequence. This sharpens section 41's model statement to "models that see the hull one vertex at a time", still computed, not a theorem (1-dependence is measured).

## 5. Registration score (PREDICTION.txt, sha 59af4229…, 11:56:44 UTC, before the 1e10 and 1e11 runs): 10 of 11

P1 pass (0.416, 0.426; flatness 1.08, 1.02). P2 pass (1.198, 1.200). P3 pass (0.044, 0.046). P4 pass (0.702, 0.689). P5 FAIL at 1e11 (0.60, 0.43; pass at 1e10: 0.77, 0.78), explained in section 2. P6 pass (0.230, 0.211; max |ρ| beyond lag 1: 0.031, 0.017). P7 pass (0.073, 0.014; beyond: 0.036, 0.035). P8 pass (0.9997, 0.9999; 0.747, 0.735). P9 pass (0.071, 0.082). P10 pass (0.884, 0.885). P11 pass (1.12, 1.08).

Classical: Klein sail / sails of lattice points above a convex curve, best approximations and intermediate fractions, three-distance theorem and Ostrowski numeration (not applicable here), Balog–Bárány strip. Ours: the residual-scale law r_v ~ p^(1/3) flat in a; the decreasing (near-triangular) law with cap ≈ 1.2 p^(1/3); the exact last-point rule and the Farey-determinant statistics; the 1-dependence of the residual sequence; the exact-expectation identity density(0) = 1/c'; the consequence for one-vertex-at-a-time models.

Files: verts.py (hull + first statistics, writes verts_<x0>.npz), stats2.py (interior statistics, laws, autocorrelations, blocks), stats3.py (dynamics), fine.py, check_nd.py, check.py (plain-integer second check), out_*.json, stats_*.json, dyn_*.json, fine_output.txt, check_nd_output.txt, check_output.txt, PREDICTION.txt, PREDICTION.sha.
