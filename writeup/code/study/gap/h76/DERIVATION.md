# The plane constant I to ten digits: exact-in-s integration, tail law, closed-form test (loops 582–585)

Setting as in h42: lines m = 0, 1, 2, ... with half-width W_m/2, W_m = 2 sqrt(2(m + phi)/lambda), points at theta_0 + m s + k;
P_edge(lambda) = E_{phi, s, theta_0}[first non-empty line holds >= 2 points]; I = int_0^inf lambda^(-1/3) P_edge dlambda.
h42 (section 68): I = 2.712520 +- 0.000010, limited by an s-grid of 16384 points and the lambda quadrature.

## 1. Exact integration over s (proved)
For fixed (lambda, phi) the theta_0-measure P(s) = |B_{m1} \ union_{m<m1} A_m| is a Boolean combination of arcs whose
endpoints are affine in s (centre -m s, fixed length). Hence P(s) is piecewise linear in s, with kinks only where two
endpoints coincide (mod 1): const_i - const_j + (alpha_i - alpha_j) s in Z. Between consecutive candidate kinks the
midpoint rule is exact, so int_0^1 P ds is a finite exact sum.
Support: P(s) > 0 requires B_{m1} to meet the gap of A_{m1-1} (otherwise B is inside that arc); the two centres are s
apart, so ||s|| < r := (L_B + 1 - W_{m1-1})/2. P(s) = P(-s) (reflection theta_0 -> -theta_0). So
int_0^1 P ds = 2 int_0^{min(r,1/2)} P ds. Arcs A_m that cannot meet B for any s in the window (centre distance
>= 1/2 - (m1 - m) r >= (W_m + L_B)/2) are discarded. Result: 2-20 candidate kinks per (lambda, phi), evaluation in ms.
Checks (`exact_s.py`, `test_big.py`): against h42's `pedge_given` on grids of 4e5 (full circle) and 2e6 points (on the
window): relative difference 1e-13 to 2e-14 at (lambda, phi) = (3, .3), (5, .7), (10, .2), (30, .55), (100, .1),
(300, .9), (1000, .4); max of P outside the window 1e-16 (zero).
The m1 = 1 case has the closed form int ds |B \ A_0| = L_B (1 - W_0) (random arcs overlap in expectation by the product
of their lengths); the code reproduces it to 1e-16 at lambda = 3.

## 2. Quadrature in phi and lambda (computed)
phi: Gauss–Legendre on pieces between the breakpoints phi = lambda/8 - m (m1 jumps) and phi = lambda/2 - m (W_{m1} = 2,
only for lambda <= 8/3); on the first piece [0, b] the substitution phi = b u^2 removes the sqrt(phi) singularity of W_0
(without it GL converged only to 1e-6 at lambda = 3). With it, 16/32/64 nodes agree to 1e-14 at lambda = 2, 2.5, 3, 6, 10, 50.
lambda: [0, 2] exact, I0 = (3/2) 2^(2/3) - (3/20) 2^(5/3) = (6/5) 2^(2/3) = 1.9048812623618; pieces [2, 8/3], [8/3, 8],
[8m, 8m + 8] up to Lambda, Gauss–Legendre on each (P_edge is C^1 with second-derivative kinks at lambda = 8m).

| run | phi nodes | lambda nodes per piece | Lambda | I(<= Lambda) | I with tail |
|---|---|---|---|---|---|
| 1 | 24 | 16 | 2048 | 2.712444797978068 | 2.71252169748555 |
| 2 | 48 | 32 | 2048 | 2.712444798281157 | 2.71252169778863 |
| 3 | 24 | 16 | 4096 | 2.712491179904515 | 2.71252169748555 |
| 4 | 48 | 16 | 2048 | 2.712444798025760 | 2.71252169753324 |
| 5 | 24 | 64 | 2048 | 2.712444797718559 | 2.71252169722604 |

Runs 1 and 3 agree to 5e-15 after adding their tails: the tail law of section 3 is exact to that level and the
quadrature error is independent of Lambda. Runs 1 and 4 (phi nodes 24 -> 48) differ by 4.8e-11; runs 1, 2, 5 (lambda nodes 16, 32, 64) scatter by +-3e-10
without monotone convergence: P_edge(lambda) has mild non-smooth points inside the lambda pieces (structure changes of
the arc configuration at the phi-breakpoints) that Gauss-Legendre resolves only to this level. The lambda quadrature is
the limiting error: +-4e-10.

## 3. Tail law (computed; the second coefficient is conjectured exact)
`tail_fit.py`: lambda^2 P_edge(lambda) - 8/3 at lambda = 500 ... 8000 fits c3/lambda + c4/lambda^2 + c5/lambda^3 with
c3 = 1.4e-7 (zero), c4 = 10.6661, c5 = 0.54; the two-term fit gives c4 = 10.6676. So
    P_edge(lambda) = 8/(3 lambda^2) + 32/(3 lambda^4) + O(lambda^-5),      32/3 = 10.6667,
checked at lambda = 1000: 2.666677333487e-6 against 8/3e-6 + 32/3e-12 = 2.666677333e-6 (agreement 1e-9 relative).
Tail of I beyond Lambda: 2 Lambda^(-4/3) + (16/5) Lambda^(-10/3) = 7.68995e-5 + 2.9e-11 at Lambda = 2048.

## 4. Result
    I = 2.7125216975 +- 0.0000000004   (mean of runs 1, 2, 4, 5; error = their spread; 9-10 digits)
    C_v = 2 I / pi^2 = 0.5496718181,   c' = 2^(1/3) C_v = 0.6925430942,   4 I / pi = 3.4536898912.
h42's 2.712520 +- 0.000010 was correct within its bar (difference 1.7e-6).

## 5. Closed-form test (null)
`pslq.py` at tolerance 1.5e-9 on I, I - I0, 4I/pi, 2I/pi^2, I^2, I^3 against {pi, pi^2, ln 2, ln 3, zeta(3), 2^(1/3),
2^(2/3), 3^(1/3), sqrt 2, sqrt 3, Gamma(1/3), Gamma(2/3), pi/sqrt 3, gamma, Catalan, sqrt pi}: integer relations
a x + b + c1 k1 = 0 (|coeff| <= 60), a x + b + c1 k1 + c2 k2 = 0 (|coeff| <= 20), and x = (p/q) k^e (q <= 60,
e in {+-1, +-1/2, +-1/3, +-2/3, +-2}). Nothing found; the chance level for a spurious hit was 0.003. Sanity check: the
same routine recovers 5 I0 - 6 2^(2/3) = 0 from I0 given to ten digits. No closed form of the tested shapes exists to
ten digits.

## 6. Reference values (ten digits, `tail_rows.json`)
P_edge(3) = 0.3038044317, P_edge(5) = 0.1299334182, P_edge(10) = 0.02793735564, P_edge(100) = 2.667734873e-4,
P_edge(1000) = 2.666677333e-6.

Labels: section 1 proved; sections 2, 4, 6 computed; section 3 computed (coefficient 32/3 conjectured exact);
section 5 null result at 1e-9.
