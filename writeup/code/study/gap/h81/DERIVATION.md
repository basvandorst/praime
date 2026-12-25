# P_edge exactly for lambda >= 8; the tail expansion derived; I reduced to elementary pieces plus 2F1 values (H81)

Model (h42/h73 convention): lines m = 0, 1, 2, ... with W_m = 2 sqrt(2(m + phi)/lambda), points theta_0 + m s + k,
(phi, theta_0, s) uniform on [0,1)^3. P_edge(lambda) = P(first non-empty line holds >= 2 points).

## 1. Exact formula for lambda >= 8 (proved in the model)
Let m1 = first line with W >= 1 (m1 = ceil(lambda/8 - phi) >= 1 for lambda >= 8). Lines m < m1 hold <= 1 point, line m1
is always non-empty (open interval of length >= 1) and holds <= 2 points since W_{m1}^2 = W_{m1-1}^2 + 8/lambda < 2 (h73).
So the edge event is: lines 0..m1-1 empty and line m1 holds 2 points. Write theta_{m1} = 1/2 + x (x in [-1/2, 1/2)),
then line m1 has 2 points iff |x| <= T := (W_{m1} - 1)/2, and line m1 - j is empty iff ||1/2 + x - j s|| >= W_{m1-j}/2,
i.e. (no wrap, since |x - j s| <= 2 m1/lambda + 2/lambda < 1/2 on the relevant set) |x - j s| <= r_j := (1 - W_{m1-j})/2.
Lemma (convexity). r_j >= j r_1 + (j - 1) T for 1 <= j <= m1. Proof: f(j) := 1 - sqrt(W_{m1}^2 - 8 j/lambda) is convex in j
with f(0) = -2T, f(1) = 2 r_1, so f(j) lies above its chord extrapolation j f(1) - (j - 1) f(0) = 2 j r_1 + 2 (j - 1) T.
Consequence: for |x| <= T, the constraint |x - s| <= r_1 implies |x - j s| <= r_j for every j >= 2 (the lower and upper
bounds (x -+ r_j)/j are monotone in j exactly when the Lemma holds). Hence the admissible set is {|x| <= T, |x - s| <= r_1},
of measure 2T . 2 r_1, and, with delta := m1 + phi - lambda/8 uniform on [0,1),

    P_edge(lambda) = int_0^1 (sqrt(1 + 8 delta/lambda) - 1)(1 - sqrt(1 - 8 (1 - delta)/lambda)) d delta      (lambda >= 8).

Only s near 0 (mod 1) contributes: the j = 1 constraint forces ||s|| <= 2/lambda; near other rationals a/b the j = 1 line
cannot be empty. The same form (1 - W_0)(W_1 - 1) is h73's lambda <= 8, phi < lambda/8 piece (m1 = 1).

Closed form (sympy, closed.py): with e = 8/lambda,
    P_edge = (sqrt(1+e) - sqrt(1-e))/(6e) + 5 (sqrt(1+e) + sqrt(1-e))/12 - 1 + (e/4) ln((1 + sqrt(1+e))/(1 + sqrt(1-e))).
Checks (pedge_exact.py, reduce_I.py): P(10) = 0.027937355636833, P(100) = 2.66773487282990e-4, P(1000) = 2.66667733348694e-6
(h76 exact-in-s evaluator: 0.02793735564, 2.667734873e-4, 2.666677333e-6); P(8) = 0.0453013 (h73 MC 0.0455 +- 0.0003).

## 2. Expansion (derived)
With a = e delta, b = e (1 - delta): (sqrt(1+a) - 1)(1 - sqrt(1-b)) = sum_n sum_i (-1)^(i+1) |b_i| |b_(n-i)| a^i b^(n-i),
b_i = binom(1/2, i). The order-n term is antisymmetric under delta <-> 1 - delta for odd n, so all odd powers vanish.
    P_edge(lambda) = 8/(3 lambda^2) + 32/(3 lambda^4) + 768/(5 lambda^6) + 73216/(21 lambda^8) + O(lambda^-10)
    (e-series e^2/24 + e^4/384 + 3 e^6/5120 + 143 e^8/688128 + ...; coefficients c_n = sum_i (-1)^(i+1)|b_i||b_(n-i)| i!(n-i)!/(n+1)!).
The 8/3 and the zero lambda^-3 term are now derived; h76's fitted 32/3 (to 5e-5) is exact; h76's "0.54/lambda^3" next term
was the lambda^-6 term 153.6/lambda^6 seen through the fit window.

## 3. Reduction of I (proved in the model; numbers computed, mpmath dps 30)
    I = I_[0,2] + I_[2,8/3] + I_[8/3,8] + I_[8,inf)
    I_[0,2]   = (3/2) 2^(2/3) - (3/20) 2^(5/3)                      = 1.904881262361839 (exact; P = 1 - lambda/4)
    I_[2,8/3] = int lambda^(-1/3) [sqrt(lambda(lambda-2))/3 - lambda/4 + 1 + (2/lambda) asinh(sqrt((lambda-2)/2)) - (5/3) sqrt((lambda-2)/lambda)]
                                                                     = 0.2139336566192900
    I_[8/3,8] = int lambda^(-1/3) [sqrt(lambda(lambda+8))/48 - 1 + (2/lambda) asinh(sqrt(lambda/8)) + (5/12) sqrt((lambda+8)/lambda)]
                                                                     = 0.4649501051081507
    I_[8,inf) = 8^(2/3) int_0^1 e^(-5/3) P_edge(e) de                 = 0.128756673703601172705986786851
              = 8^(2/3) sum_{n even >= 2} c_n/(n - 2/3)               (partial sums 0.12875650 at n = 50, 0.12875667 at 400)
    I         = 2.71252169779288127963989392654
h76's quadrature value 2.7125216975 +- 4e-10 is 2.9e-10 below this (inside its bar; its 48/32 run gave 2.71252169778863).
Derived constants: C_v = 2I/pi^2 = 0.549671818, c' = 2^(1/3) C_v = 0.692543094, 4I/pi = 3.453689891.

## 4. Closed form: not elementary (computed)
P_edge is elementary on every piece (square roots, asinh/log), but the lambda^(-1/3) weight turns each piece into
Gauss hypergeometric values: sympy gives I_[2,8/3] and I_[8/3,8] as combinations of 2F1(-1/2, 1/6; 7/6; 1), 2F1(-1/2, 1/6; 7/6; 4/3),
2F1(-1/2, 7/6; 13/6; .), 2F1(-1/6, 3/2; 5/2; 4/3 and 2), 2F1(5/6, 3/2; 5/2; .) with Gamma(1/6), Gamma(7/6), Gamma(13/6) prefactors
plus the asinh integrals int asinh(.) lambda^(-4/3); the tail I_[8,inf) is a combination of 2F1(3/2, 5/3; 5/2; .) and
2F1(3/2, 8/3; 5/2; .) at arguments 1 and 2 (individually divergent at e = 0, finite in combination) plus the log integrals.
2F1 at argument 1 collapses to Gamma ratios, at 4/3, 2, -1 it does not. PSLQ at 26 digits (pslq30.py) on I, I_[2,8],
I_[8,inf) and h73's Delta-piece 0.42891837943257834 against {1, 2^(1/3), 2^(2/3), sqrt2, sqrt3, pi, pi sqrt3, pi 2^(1/3),
pi 2^(2/3), ln2, ln3, ln2 2^(k/3), ln(1+sqrt2), asinh(1) 2^(k/3), Gamma(1/3)^3/pi, Gamma(2/3)^3, sqrt3 2^(k/3), sqrt2 2^(k/3),
pi sqrt3 2^(k/3)} (24 constants): no relation with coefficients below 2000 (the returned vectors are dense noise). A first
run that included both pi sqrt3 and Gamma(1/3)Gamma(2/3) found only the reflection formula Gamma(1/3)Gamma(2/3) = 2 pi/sqrt3,
a warning that the basis must be independent. So I = (3/2)2^(2/3) - (3/20)2^(5/3) + (hypergeometric remainder 0.807640435);
the remainder resists an elementary form, the same for Delta's G-piece.

## Status
Proved in the model: the lambda >= 8 formula (convexity lemma), the vanishing of odd orders, the closed form of P_edge.
Derived: 8/3, 32/3, 768/5, 73216/21. Computed: I to 30 digits in the model (2.712521697792881...), the 2F1 structure, the PSLQ null.
Files: pedge_exact.py, reduce_I.py, closed.py, closed28.py, series_check.py, series2.py, pslq30.py.
