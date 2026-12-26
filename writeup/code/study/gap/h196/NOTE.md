# h196: the function-field analogue of Theorem N (loops 1203-1210, 10:05-10:25 UTC, 26 Dec 2026)

Question (brief): does the F_q[t] analogue of the hull problem (sawtooth harmonic
Σ_x e(hY/x), tilted amplitude Φ_h({Y/x²}), single-Y fluctuation) have a PROVABLE
every-Y statement via Weil, and what does that say about Z?

Files: `sweep.py`/`sweep.json` (all Y, histogram sweep, 20 cases), `sweep2.py`/`sweep2.json`
(spectra of |S_1|, growth with n-d), `tilt.py`/`tilt.json` (tilted sums, hit counts, quadraticity),
`tab.py` (sub-sum structure at d = n, direct bent test). All runs under 2 minutes total.

## 1. Set-up (derived)

F_p[t], p prime (2, 3, 5, 7). Y monic of degree 2n, x monic of degree d; the band is
2n/3 < d ≤ n (x between Y^{1/3} and Y^{1/2}). Y = Qx + r, deg r < d; {Y/x} := r/x; the
additive character ψ(f) = e(res f / p), res = coefficient of t^{-1}. Then
ψ(Y/x) = e(coeff_{d-1}(Y mod x)/p): it reads the TOP coefficient of the fractional part.

* The lattice-point count itself is degenerate in F_q[t] (proved): #{(x, Q) : deg(Y - Qx) ≤ h}
  with deg x ≤ h is exactly q^{h+1-deg x} for every Y (the ball of radius h is a union of
  cosets of x·V_{h-deg x}). All fluctuation sits in h < deg x < 2n - h.
* The right statistic is the thin-neighbourhood count N(Y; d, m) = #{x : deg(Y mod x) ≤ d - m}
  = #{(x, Q) : deg(Y - Qx) ≤ d - m} (the analogue of "{Y/x} within q^{-(m-1)} of 0"), mean
  q^{d-m+1}, and its signed version S_1(Y) = Σ_{deg x = d} ψ(Y/x) (the analogue of
  Σ_{x ~ X} e(Y/x), the sawtooth harmonic). Y enters only through its top 2n - d + m
  coefficients, so one histogram over all q^{2n} products Qx gives EVERY Y at once (exhaustive,
  no sampling, for q^{2n} ≤ 5^{12}).
* Dual form (derived): N(Y; d, m) = q^{-(ℓ-1)} Σ_χ χ̄(Y*) L_d(χ) L_{2n-d}(χ), ℓ = 2n - d + m, χ over
  the q^{ℓ-1} "short-interval" characters (Keating–Rudnick: characters of (F_q[t]/t^ℓ)^* trivial on
  F_q^*, applied to the reversed polynomials), L_d(χ) = Σ_{deg x = d} χ(x*) = the u^d coefficient
  of L(u, χ). Weil (RH for curves): |L_d(χ)| ≤ C(ℓ-2, d) q^{d/2}. Consequences:
  - Var_Y N = q^{-2(ℓ-1)} Σ_{χ≠1} |L_d L_{2n-d}|² ≤ C² q^{d-m+1} = C² × mean: square-root
    cancellation ON AVERAGE over Y is a theorem in F_q[t] (this is the fixed-q skeleton of the
    Keating–Rodgers–Roditty-Gershon–Rudnick divisor variance; nothing new).
  - Pointwise in Y the same expansion gives only |N - mean| ≤ C² q^n (triangle inequality over the
    q^{ℓ-1} characters), WORSE than the mean q^{d-m+1}. The every-Y problem in F_q[t] is a sum over
    the dual group (characters) of Weil-bounded terms, and the triangle inequality over the dual
    variable loses q^{(ℓ-1)/2}: the exact analogue of the K_0 wall of section 234 (triangle
    inequality over R). Weil controls each harmonic; it does not control the sum over harmonics
    at one Y. So: NO provable every-Y statement comes from Weil here. (derived)

## 2. What the exhaustive computation shows (computed; all Y)

Exact laws seen in every case (p = 2, 3, 5; 2n = 6..20; d = n, n-1, n-2, n-3):

* E_Y |S_1|² = q^d exactly (proved: distinct x give distinct additive characters of Y; checked to
  1e-12 in all 20 cases). Same as Z (mean square = diagonal, h175).
* Var_Y N(Y; d, m) = (m-1)(1 - 1/q) × mean, exactly, for m = 2, 3, in all cases (computed,
  unexplained: an exact fixed-q variance formula, presumably Σ_{χ≠1}|L_d L_{2n-d}|² collapses).
* **d = n (top of the band): |S_1(Y)| = q^{n/2} for EVERY Y, for odd q** (p = 3: n = 4..8;
  p = 5: n = 3..6; p = 7 via the bent test n = 3, 4). Not for p = 2 (|S_1|² ∈ {0, 2^{n+r}}, max
  2^{n/2}·4). Reformulation (derived): writing s = 1/t, x = t^n B(s)^{-1}... precisely
  1/x = s^n/A(s), A(s) = 1 + a_{n-1}s + ... + a_0 s^n; the first n coefficients v = (c_1..c_n) of
  1/A are a bijection of the a's; S_1(Y) = e(y_{n-1}) Σ_{v ∈ F_q^n} e(θ(v) + ⟨v, y⟩) with
  y = (y_n..y_{2n-1}) and θ(v) = c_{n+1}; and by inverting the truncation,
  θ(b) = [s^{n+1}] (1/B(s)), B = 1 + b_1 s + ... + b_n s^n.
  **So the statement is: the (n+1)-th coefficient of the reciprocal power series of a generic
  polynomial of degree n with constant term 1 is a BENT function of its n coefficients, for odd q.**
  Checked directly by Walsh transform (`tab.py`): |W|² = q^n at every point for (p, n) = (3, 3..6),
  (5, 3), (5, 4), (7, 3), (7, 4); false for p = 2. θ is NOT quadratic for p = 3, n ≥ 5 and p = 5
  (nonzero third differences, `tilt.py` (A)), so this is not a plain Gauss sum; it is a
  non-quadratic planar function. Label: computed (exact in all tested cases), unproved.
* d < n: the spectrum of |S_1|²/q^d is discrete ({0, 1, 3, 4, 9} for p = 3, d = n-1: stacked Gauss
  sums), max|S_1|/q^{d/2} = 3.0, 3.6, 4.0, 3.5 (p = 3), 3.2, 4.1, 3.1 (p = 5), against Gaussian
  extremes 2.8-3.6, with one structured outlier: (p, 2n, d) = (5, 10, 4) reaches q·q^{d/2} =
  q^{n-d/2} exactly (van der Corput's second-derivative bound q^{n-d/2}, the one that beats the
  trivial bound q^d exactly when d > 2n/3 — the band condition x > Y^{1/3} in F_q[t] clothing;
  Y = t^{10} + 3t^5 + ...). For n - d = 2 the vdC value q^{n-d/2} = 9 q^{d/2} is never approached
  (3.5-4.0). Label: computed. Reading: every-Y square-root cancellation of the sawtooth harmonic
  holds on the band in F_q[t] with a constant that grows at most like the Gaussian extreme, and
  is EXACT at the top.

## 3. The tilted sum and the hit count (computed)

Slow coordinate: Y mod x² = r_1 x + r_0, (a, b) = top two coefficients of r_1 ({Y/x²}); fast
coordinate c_0 = top coefficient of r_0 ({Y/x}). Three sums: S_1; S_2^{ind} = Σ_x ψ(Y/x) 1[a = 0];
S_2^{rand} = Σ_x ψ(Y/x) G(a, b) with G a fixed random unimodular function on F_p²; and the vertex
analogue Hit(Y) = Σ_x 1[the top 1 + z leading coefficients of r_0 vanish], z = min(2, leading
zeros of r_1): a window whose size q^{-(1+z)} depends on the slow coordinate.

* d = n: EVERYTHING is rigid. |S_2^{rand}| = q^{n/2} for every Y and every G; |S_2^{ind}| = q^{n/2};
  Hit has sd/√mean = 0.18 (p = 3), 0.07 (p = 5), max deviation 0.6√mean. Reason found (`tab.py`,
  derived + computed): at d = n, Y mod x² = Y - x², so r_1 = Q - x and the slow coordinate
  a = y_{2n-1} + 2c_1 is an AFFINE function of the fast frequency vector v; the sub-sums
  T_{ab} = Σ_{x: slow = (a,b)} ψ(Y/x) vanish except for ONE class (a, b) = (0, 0) (p = 3 n = 4, 5;
  p = 5 n = 4; for p = 5 n = 3 the mass q^n is split equally over the five b at a = 0). So in
  F_q[t] at the top of the band the two-variable problem collapses: there is no independent slow
  coordinate (no continuity in x: {Y/x²} is determined by the same top coefficients as {Y/x}),
  and the whole content is the one-variable bent identity. The Z-problem's difficulty (a slow
  coordinate {Y/x²} moving continuously against the fast {Y/x}, section 234 (3)) has NO analogue
  at d = n in F_q[t].
* d < n: |S_1|, |S_2^{rand}| ≤ 2.6 q^{d/2}; |S_2^{ind}| ≤ 2 q^{d/2} (p = 3; exactly 2 in units
  of q^{d/2}: discrete spectrum again) and 2.6 q^{d/2} (p = 5); Hit: max |Hit - mean|/√mean = 3.25
  (p = 3, 2n = 12, d = 4, 300 Y), 3.16 (p = 3, 2n = 8, d = 3, all 6561 Y), 2.9 (p = 5), against
  Gaussian extremes 3.4-4.2; relative deviations up to 1.2 only when the mean is < 10.
  Nothing at the scale q^d; nothing structured beyond stacked Gauss sums.
* Provability of the tilted sum in F_q[t] (derived): the amplitude G(a, b) reads coefficients
  t^{2d-1}, t^{2d-2} of Y - Q'x² (deg Q' = 2n - 2d), i.e. additive characters e(λ coeff_{2d-1}(Q'x²))
  of MIDDLE coefficients of a product. These are not Hayes characters (not multiplicative), so the
  dual expansion has no L-function: Σ_{x,Q'} χ((Q'x²)*) e(λ·coeff_{2d-1}(Q'x²) + μ·coeff_{d-1}(Q'x²))
  is a mixed multiplicative/additive sum over products with no Weil/Deligne handle at fixed q
  (Deligne needs q^{1/2} > degree ≈ n). Exactly as in Z: the sawtooth harmonic is handled per
  frequency (Weil here, exponent pairs there), the rough amplitude in {Y/x²} is not.

## 4. Answers to the brief

(1) Analogy for Z: F_q[t] supports the every-Y square-root conjecture for the sawtooth harmonic
    on the whole band (exact at the top, Gaussian-size maxima below, stacked Gauss sums with the
    vdC value q^{n-d/2} attained only at n - d = 1). It gives no information about the TWO-variable
    (tilted) problem at the top of the band, because that problem is degenerate there (section 3).
(2) Provability: Weil controls each dual term (character); the every-Y statement is a sum over the
    dual group, where the triangle inequality loses exactly as the K_0 wall does in Z. No
    Weil/Deligne route to an every-Y bound at fixed q. The random regime of Theorem N is intrinsic
    in this sense; the function-field "other path" to 48 CLOSES as a proof route.
(3) What IS provable-looking and new to us in F_q[t]: the bent identity
    |Σ_{deg x = n} ψ(Y/x)| = q^{n/2} for every Y of degree 2n, odd q, equivalently
    "[s^{n+1}](1/B) is bent on F_q^n". A proof would need the balancedness of all derivatives of
    the reciprocal-series coefficient; the Z-analogue would be an EXACT modulus for Σ_{x ~ √Y} e(Y/x),
    which is false in Z (Voronoi fluctuations), so the Frobenius structure that makes it exact has
    no integer counterpart — the missing ingredient is not a bound but a rigidity that Z lacks.
    Side note (out of scope): the exact variance law Var N(Y; d, m) = (m-1)(1 - 1/q) × mean deserves
    a one-line proof from the character expansion.

Labels: section 1 derived; section 2 proved (mean square), computed (bent identity, variance law,
spectra); section 3 derived + computed; section 4 (1)-(3) reasoned. No registered predictions
(exhaustive computations, no sampling bias except the 100-300-Y samples in `tilt.py` (B)).
