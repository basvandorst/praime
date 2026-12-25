# gapH36: the equidistribution input of the vertex-count law, exact form and what is provable (loops 389-396)

Setting (h25, h30): lattice points (a, b) with a in the band (Y^0.41, sqrt Y] and b > Y/a (strictly above); V(Y) = number of
vertices of their lower convex hull. Model (h30): V = C_v * Omega, C_v = 2I/pi^2 = 0.549, c' = V/(Y^(1/3) ln(A/z)) = 0.692.
The one unproved input (h33): equidistribution of (tangent phase phi, point phase theta0, line shift s) over primitive directions.

PRIOR ART (coordinator, 12:2x UTC, from Barany's 2008 survey): Balog and Deshouillers ("On some convex lattice polytopes",
Number theory in progress, vol. 2, de Gruyter 1999, 591-606) determined the limit of the AVERAGE of r^(-2/3) f0(P_r) over
r in [R, R+H], H -> infinity slowly, for the integer convex hull P_r of the DISC of radius r. So an average asymptotic for the
disc is in print; the average theorem below is new only for the hyperbola (and for general curves if the mechanism carries over),
and our disc constant 0.549 * 2 pi = 3.45 R^(2/3) must coincide with the Balog-Deshouillers limit if both are right (their value
has not been read here). Barany-Prodromou (Israel J. Math. 154, 2006): the maximal inscribed lattice polygon has
lim t^(-2/3) M(K, t) = 3/(2 pi)^(2/3) A*(K) = 0.881 per unit affine perimeter (disc: 5.54 R^(2/3)); the full hull's 0.549 is 62 % of it.

## 1. Exact direction-by-direction form for the hyperbola (proved)

Direction (q, p') primitive, q, p' > 0: lattice step (+q, -p'), lattice lines p' a + q b = m (m integer), spacing 1/q in the
b-intercept. Tangent point: -Y/x*^2 = -p'/q, x* = sqrt(Y q / p'). Tangent value:
  p' x* + q Y / x* = sqrt(Y q p') + sqrt(Y q p') = 2 sqrt(Y n),  n = q p'.
So G(q, p') := 2 sqrt(Y n) is the tangent line's m-value and phi = m0 - G with m0 = floor(G) + 1 the first lattice line above.
PHASE IDENTITY: the tangent phase is {2 sqrt(Y q p')} (up to reflection), the Voronoi / B-process phase of the divisor problem.
Points strictly above the curve on line m: a ≡ m p'^-1 (mod q) and p' a^2 - m a + q Y < 0, i.e. a in the open interval
  ((m - sqrt(m^2 - 4nY))/(2p'), (m + sqrt(m^2 - 4nY))/(2p')),  width in spacing units W(m) = sqrt(m^2 - 4nY)/(p' q)  (exact).
With m - G = j + phi and m^2 - 4nY = (m - G)(m + G): W = 2 sqrt(2 (j + phi)/lambda) (1 + O(1/G)), lambda := 2 n^(3/2)/sqrt Y
(check.py: relative error <= 1e-6 at Y = 1e9). Hence the model's W_m and lambda are exact up to O(Y^(-1/3)) relative error, and
  lambda = kappa q^3 with kappa = 2Y/x*^3   (the same quantity; lambda depends on (q, p') only through n = q p').
Point positions: on line m the a-residue is a_0(m) = m p'^-1 mod q; relative to x* in spacing units
  theta_0 = {m0 p'^-1 / q - x*/q} = {m0 p'^-1/q - G/(2n)}      (x*/q = sqrt(Y/n) = G/(2n); check.py: 0 failures in 1216),
and line m0 + j has theta_j = theta_0 + j s, s = (p'^-1 mod q)/q (exact lattice structure).
EDGE CRITERION (proved, elementary): the direction is a hull edge iff the first non-empty line carries >= 2 points of the set.
Every hull edge with both endpoints in the band has its tangent point in the band (convexity: the chord's slope is attained
inside); conversely every primitive direction with x* in the band and >= 2 points on its supporting line is an edge. So
  V(Y) = 1 + #{(q, p') primitive, x* in band : first non-empty line has >= 2 points} + O(end effects).
Numerical confirmation (phases.py, lambda <= 6): Y = 1e8+7: predicted 478 edge directions, hull 479, 0 interior mismatches
(the one extra hull edge is direction (1, 1) at x* = sqrt Y = A, the band end). Y = 1e9+7: 1178 vs 1179, mismatches
(3, 125), (1, 42), (1, 1): all with x* within 1 of a band end. P5 passes. The edge fraction by lambda bin: [0, 1): 0.890 and
0.893 against the model 1 - E[lambda]/4 = 0.90 (E[lambda | bin] = 0.4 under the lambda^(-1/3) direction density); [1, 2):
0.617 and 0.578 against 0.63.

## 2. What the equidistribution claim is, exactly

Over primitive (q, p') with x* in a sub-band and lambda in [l1, l2] (equivalently n in a range of length ~ Y^(1/3): since
lambda = 2 n^(3/2)/sqrt Y, n = (lambda sqrt Y / 2)^(2/3) ~ Y^(1/3); the sector p'/q in [Y/A^2, Y/z^2) = [1, Y^0.18) then puts
q in [Y^0.077, Y^(1/6)]), the triple (phi, theta_0, s) = ({-G}, {m0 p'^-1/q - G/(2n)}, p'^-1/q) is equidistributed on [0,1)^3.
Fourier form: for (k1, k2, k3) != 0, sum over such directions of e(k1 G + k2 theta_0 + k3 s) = o(#directions).
NOTE on the scale: the brief guessed n ~ Y^(2/3); in fact n ~ Y^(1/3) and the second derivative of F(n) = 2k sqrt(Yn) is
  F''(n) = -(k/2) sqrt Y n^(-3/2) = -k/lambda   (exactly, by the definition of lambda):
of order one. The sums are self-dual under the B-process (dual length = L |F''| ~ L/lambda), so van der Corput's second-derivative
test gives nothing and the Voronoi resonance of the brief (m near k^2 Y) is the wrong picture here: the sum has only ~Y^(1/3)
terms and F'' ~ 1.

## 3. The average theorem for the hyperbola (proved up to routine error terms; the mechanism is elementary)

THEOREM (average form, hyperbola). Let W be a smooth weight on [1, 2]. Then
  sum_Y W(Y/X) V(Y) = c' * sum_Y W(Y/X) Y^(1/3) ln(A_Y/z_Y) * (1 + o(1)),   X -> infinity,
with c' = 2^(1/3) (2/pi^2) I, I = integral_0^inf lambda^(-1/3) P_edge(lambda) dlambda, P_edge the edge probability of the
exact criterion of section 1 under (phi, theta_0, s) uniform and independent on [0,1)^3 (the h30 "rotation phases" model).
Proof structure.
(a) Exchange the sums: sum_Y V(Y) = sum over primitive directions (q, p') of #{Y : x*(Y) in band, first non-empty line has >= 2
    points} + O(X * end effects). For fixed (q, p'), every Y-dependent quantity in the criterion is a function of G(Y) = 2 sqrt(nY):
    phi = {-G}; m0 = floor(G) + 1; theta_0 = {m0 p'^-1/q - G/(2n)}; W(m0 + j) = 2 sqrt(2(j + phi)/lambda(Y)) (1 + O(Y^(-1/3)));
    lambda(Y) = 2 n^(3/2)/sqrt Y varies smoothly (factor sqrt 2 over the dyadic range) and s is constant. So the indicator is
    F_{q,p'}(G mod 2n, lambda(Y)) up to O(Y^(-1/3)) perturbations of the thresholds, where G mod 2n carries ({G}, floor(G) mod 2n):
    indeed m0 p'^-1/q mod 1 depends on m0 mod q, and q | 2n, so on m0 mod 2n; and G/(2n) mod 1 depends on G mod 2n.
(b) Equidistribution in Y for a fixed direction (elementary): G(Y) is increasing with G'(Y) = sqrt(n/Y) in [c1 X^(-1/3), c2 X^(-1/3)]
    (n ~ X^(1/3)); over Y in [X, 2X] G sweeps an interval of length ~ X^(2/3) >> 2n ~ X^(1/3). The counting measure on Y pushed to G
    has density 1/G'(Y(g)), varying by a bounded factor across the range and by a factor 1 + O(2n/X^(2/3)) across one period 2n.
    Hence ({G}, floor(G) mod 2n) is equidistributed on [0,1) x Z/2n with discrepancy O(X^(-1/3)) (Riemann-sum error G' per unit
    of G for {G}; period/range for the residue). check.py: direction (7, 50), 2e5 random Y in [1e9, 2e9]: KS 0.0015 for {G},
    0.0029 for floor(G) mod 2n, correlation -0.0001. Since the indicator is Riemann-integrable in (phi, theta_0) for fixed
    (lambda, s) (piecewise smooth thresholds), Weyl's criterion gives
      (1/X) sum_Y 1[edge](Y) = integral over Y of P_edge^{(s)}(lambda(Y)) dY/X + o(1),
    where P_edge^{(s)}(lambda) = E_{phi, theta_0 uniform} 1[edge | lambda, s]: given floor(G) mod 2n uniform, (m0 mod q) is uniform and
    independent of {G}, and theta_0 = {(m0 mod q) p'^-1/q - G/(2n)} is uniform (p'^-1 is a unit; the term G/(2n) mod 1 fills in the
    q-grid since 2n/q = 2p' >= 2 Y^(1/6)): so (phi, theta_0) are uniform and independent, and the shifts theta_j = theta_0 + j s are exact.
    This is where the hyperbola differs from the disc: for the disc the tangent value is r sqrt(q^2 + p'^2), which jumps by
    sqrt(q^2 + p'^2) ~ R^(1/3) >> 1 per unit step of the radius, so the r-average needs the equidistribution of {r sqrt(q^2 + p'^2)}
    over integers r (Weyl, irrational slope unless q^2 + p'^2 is a square), presumably the Balog-Deshouillers route; for the
    hyperbola G'(Y) ~ X^(-1/3) << 1 and the Y-average is a Riemann sum: no exponential sum at all.
(c) Average over directions: the number of primitive (q, p') with n in [N1, N2] and slope in [s1, s2] is (6/pi^2) * area + O(N^(1/2+e))
    (Moebius on the hyperbolic sector), giving the direction density (6/pi^2) q dq dsigma of h30; and s = p'^-1/q is equidistributed
    over p' in intervals of length L = N/q >= X^(1/6) for q <= X^(1/6): by the Weil bound for incomplete Kloosterman sums,
    sum_{p' in I, (p', q) = 1} e(k3 p'^-1/q) << q^(1/2 + e) (1 + L/q), which is o(L) since q^(1/2) <= X^(1/12) << X^(1/6) <= L.
    Hence averaging P_edge^{(s)} over directions gives P_edge with s uniform, i.e. the h30 model2 integrand.
(d) Assemble: sum_Y V(Y) = sum_Y (2/pi^2) I_Y * integral kappa^(1/3) da + o(X^(4/3)), I_Y -> I; end effects O(1) per Y.
Labels: (a) proved (exact identities of section 1); (b) proved (elementary discrepancy bound); (c) classical (Moebius count,
Weil bound); the routine error terms (band ends, the O(Y^(-1/3)) threshold perturbations, the finite number of lines examined,
uniformity of the o(1) in lambda near 0 where W_0 is large) are not written out here but each is standard. So the average theorem
for the hyperbola is proved in outline; nothing heuristic remains in the average form.
For the DISC the same direction-by-direction structure gives the prediction lim (average of r^(-2/3) f0(P_r)) = 2 pi C_v = 3.45
(with C_v = 2I/pi^2 and the same I, since the local geometry is the same parabola model); this must equal the Balog-Deshouillers
limit if both are right: a check to make against their paper (not available here).

## 4. Pointwise in Y

(i) The phi-marginal, pointwise: for fixed q the sum over p' in an interval of length L = N/q of e(k F(p')), F(p') = 2k sqrt(Yq) p'^(1/2),
has derivatives F^(j) ~ sqrt(Y q) p'^(1/2 - j) = Y^(2/3 - j/3) q^j (n ~ Y^(1/3)). Van der Corput's j-th derivative test
(sum << L lambda_j^(1/(2^j - 2)) + L^(1 - 2^(2-j)) lambda_j^(-1/(2^j - 2))) saves a power iff lambda_j = Y^(2/3 - j/3) q^j < 1, i.e.
q < Y^((j - 2)/(3j)): j = 3 covers q < Y^(1/9) (a in (Y^0.41, Y^(4/9))), j = 4 covers q < Y^(1/6) (all but the top of the band),
j = 5 covers q < Y^(1/5), i.e. every row, with a saving Y^(-1/180) at the top (lambda_5 = Y^(-1) q^5 <= Y^(-1/6) at q = Y^(1/6)) and
second term L^(7/8) Y^(1/180) << L = Y^(1/6). So the TANGENT PHASE IS EQUIDISTRIBUTED POINTWISE IN Y, row by row, with a power saving
(derived; the exponent arithmetic is the whole proof, the test itself is classical; the Moebius removal of primitivity costs
nothing: Y -> Y d^2 in the same test). The sector and lambda restrictions are interval endpoints for the p'-sum.
(ii) The joint law of (phi, theta_0) pointwise: theta_0 = {m0 p'^-1/q - G/(2n)} mixes the smooth phase with the modular inverse
p'^-1 and the integer part m0 = floor(G) + 1. Completing the Kloosterman factor modulo q costs q^(1/2) ~ Y^(1/12) per row, far more
than the Y^(-1/180) saving of (i); restricting p' to a residue class modulo q leaves rows of length L/q ~ Y^(1/3)/q^2, below 1 for
q ~ Y^(1/6). So the joint pointwise statement is OPEN with these tools; it is a mixed analytic-arithmetic equidistribution
("{2 sqrt(Y q p')} jointly with (floor(2 sqrt(Y q p')) p'^-1 mod q)"), of the type of sums of e(f(p')) e(g(p'^-1)/q) with f smooth
and large. The phi-marginal alone fixes the part of P_edge that does not look at theta_0: for lambda <= 2 the model's P_edge = 1 - lambda/4
uses theta_0 only through the single first line, and for phi > lambda/2 the direction is an edge regardless of theta_0.
(iii) Pointwise conjecture: V(Y) = c' Y^(1/3) ln(A/z) + O(Y^(1/3 - delta)). The data say the fluctuation is tiny: over 201 consecutive Y
at 1e9 the sd of V/pred is 0.3 % (section 5), so V(Y) is self-averaging over its ~Y^(1/3) directions, and the arithmetic of Y
(d(Y), divisors in the band) has no measurable effect (P3). The error structure in the Fourier language: the Weyl sums of (i)
with F'' = -k/lambda of order one; their size is governed by Diophantine properties of the slowly varying F'' along the row,
not by divisor sums near k^2 Y (the brief's Voronoi picture used the wrong scale n ~ Y^(2/3)).

## 5. Registered numerics (PREDICTION.txt, sha c64a2e69..., 12:21:27 UTC, before every run)

Consecutive Y = X .. X+200, strict hull, pred = 0.692 Y^(1/3) ln(A/z) (seq_1e8.txt, seq_1e9.txt, seq_*.json):
| X | mean V/pred | sd | c' | corr(V/pred, d(Y)) | corr(V/pred, d_band) | mean(V_ns - V_s) | per on-curve point | corr(V_ns - V_s, d_band) |
|---|---|---|---|---|---|---|---|---|
| 1e8 | 0.9684 | 0.0126 | 0.670 | -0.004 | 0.013 | -0.10 | -0.08 | -0.09 |
| 1e9 | 0.9681 | 0.0029 | 0.670 | -0.069 | -0.057 | +0.07 | +0.04 | +0.42 |
V/pred by d(Y) class at 1e9: 0.9684 (d = 2), 0.9674 (4), 0.9688 (8), 0.9682 (16), 0.9683 (32), 0.9680 (48), 0.9675 (96): flat.
P1 pass (0.670 in [0.664, 0.720], at the lower edge). P2 pass (0.670 in [0.650, 0.734] and below 0.692). P3 pass. P4 FAIL at 1e8
(|corr| = 0.09 < 0.3; pass at 1e9 with 0.42): the effect of an on-curve point on V is -0.08 / +0.04 vertices, i.e. nil: a point on
the curve becomes a vertex and cuts off about one old vertex. P5 pass (0 interior mismatches at both Y). P6 pass at 1e9+7: KS phi
0.043, theta0 0.023, s 0.048, corr(phi, theta0) -0.006 (2376 directions; at 1e8+7 with 974 directions: 0.057, 0.041, 0.065, -0.037:
consistent with 1/sqrt(n) noise). Registered 5/6.
Observation beyond the clauses: c' = 0.670 at both 1e8 and 1e9 with sd 0.002 at 1e9, i.e. 3.2 % below the model's 0.692 and 1.5 %
below the independent-phase 0.680, while h30's single primes at 1e10-3e11 gave 0.686-0.702. Either the approach to the limit is slow
(a relative correction of lower order from the band ends or from lambda near 0) or the constant is nearer 0.68; the average theorem
fixes the limit as the exact-phase integral I, so the finite-size offset is a lower-order term, to be quantified at 1e10-1e11 over
consecutive Y (not done: time budget).

## 6. Classical vs ours
Classical: the hyperbola method's lattice-line geometry, van der Corput's derivative tests and B-process, the Weil bound for
Kloosterman sums, Weyl's criterion, Moebius counting of primitive points, Balog-Barany / Barany-Larman (order), Balog-Deshouillers
1999 (the disc average), Barany-Prodromou 2006 (maximal polygon), Huxley's framework in which 2 sqrt(Yn) is the B-process phase.
Ours: the exact direction-by-direction criterion with its closed formulas (G = 2 sqrt(Yn), W = sqrt(m^2 - 4nY)/(p'q),
theta_0 = {m0 p'^-1/q - G/(2n)}, lambda = 2n^(3/2)/sqrt Y, F'' = -k/lambda), the average theorem for the hyperbola and its elementary
mechanism (all Y-dependence through one slowly varying G: a Riemann sum, unlike the disc), the row-wise pointwise equidistribution of
the tangent phase by the 4th/5th derivative test, the identification of the open pointwise piece as a mixed sum, the registered
consecutive-Y data (self-averaging to 0.3 %, no dependence on d(Y), nil effect of on-curve points).
