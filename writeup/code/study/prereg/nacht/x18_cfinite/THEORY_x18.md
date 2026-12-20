# X18 theory: where the returned mass sits, and what that does to c (2026-12-18)

Notation as in X16 THEORY.md: f = Lambda on odd n <= x, R(h), E(h) = R(h) - S(h)(x-h), D, W1 = 2 sum S^2 (x-h),
kappa = 1 + T3 + T4 + c W1/D. b = (gamma + log 2 pi)/2 = 1.207546.

## 1. The window identity (exact)

For every interval I = (t, t+H] the pair count inside I is fixed by the 1-point data of I:

    #pairs_I = (psi_I^2 - sum_I Lambda^2)/2,   sum_I Lambda^2 = int_t^{t+H} log s ds  (+ O(sqrt H)).

HL (singular series, translation invariant, Montgomery-Soundararajan constant) predicts
H^2/2 - (1/2) H log H + (1/2)(1 - 2b) H for every interval of length H. With psi_I = H + mu_I + Delta_I
(mu_I = mean 1-point offset, a modulation that cancels in kappa, X16 sect. 1), the expected excess of the
true pair count over HL in the window is, exactly,

    W(t,H) = (1/2) V(t,H) + b H - (1/2) J(t,H),
    J(t,H) = int_t^{t+H} log s ds - (H log H - H),   V(t,H) = E[(Delta(t+H) - Delta(t))^2].

Checks: t = 0 gives W = bH + V/2 (X16's sum rule: bx + Delta^2/2). For t >> H, J = H log(t/H) + H + ... and the
MS short-interval variance V = H log(t/H) + (1 - 2b) H gives W -> 0: HL is right for windows away from the
origin. So the returned mass b x is NOT spread uniformly over all pairs (X16's assumption): a uniform relative
excess eps = 2b/x would give W(t,H) = b H^2/x for every window, which violates the identity for every
sub-window. The excess sits on pairs whose separation is comparable to their distance from the origin.

## 2. V from the zeros (dilation-averaged, diagonal)

V(t,H) = t G(H/t), G(u) = sum_rho |(1+u)^rho - 1|^2/|rho|^2 (random phases, all zeros; 100,000 Odlyzko zeros from
x15_denoise/dl/zeros1 plus an analytic tail). This is exactly scale free. Numerical check (work/zdiag.py):
V/H - (J - 2bH)/H = 0.002, 0.005, 0.017, 0.052, 0.167 at u = H/t = 0.001, 0.003, 0.01, 0.03, 0.1, i.e. the
diagonal zero sum reproduces the MS constant 1 - 2b with no extra input, and W(t,H) ~ 0.9 H^2/t at small u.
At t = 0, V = H sum 1/|rho|^2 = 0.04624 H.

## 3. Four-point excess from window totals (pairwise additive, as X16)

With the excess of the 4-point function pairwise additive in its six pairs (X16 sect. 3), the two h-pairs cancel
against the cross term and the excess at shift h is S(h)^2 times the integral of the pair-excess measure C over
the four cross pairs of the parallelogram (n, n+h, m, m+h), n, m in [0, w], w = x - h. Every such integral is a
combination of window totals (inclusion-exclusion, derived in work/wmodel.py), so with x = 1, theta = h/x:

    I(theta) = 2 W(0,w) + 2 W(h,1) + 2 [W(0,1) - W(0,h) - W(w,1) + W(min(h,w), max(h,w))],
    c = int_0^1 I(theta) d theta   (since W1 = 2 sum S^2 w carries the same S^2 average).

Checks: uniform W = b H^2 gives c = 8b/3 = 3.2201 (X16 reproduced); the exact identity of sect. 1 with V from
sect. 2 gives (work/wzero.py), with no fitted constant,

    c_win = 3 b - (1/2) log 2 + 2 sum_rho 1/|rho|^2
          = 4 + (7/2) gamma - (1/2) log 2 pi - (5/2) log 2 = 3.36845

(pieces: b H in every window: 3b = 3.6226; -J/2: -0.3466, equal to -(1/2) log 2 to 4 digits (numerical, not
proved); V/2: 0.0924 = X16's c_zeta).
The model is scale free: c_win does not depend on x (corrections O(log^2 x / x)).

Other placements of the same total, for comparison: all excess at the origin (pairs with one point at n -> 0):
c = 2b = 2.4151; positive part of the arithmetic excess (V set to max(0, J - 2bH)): 3.2797.

h-profile: I(theta)/(1-theta)^2 = 9.80, 10.08, 9.85, 13.48, 27.87, 54.57 at theta = 0.05, 0.25, 0.5, 0.75, 0.9,
0.95 (flat 8b = 9.66 in the uniform model): the window model puts extra excess at large shifts h -> x.

## 4. What this rules out as the source of a finite-x law

* Where the returned mass sits in position: the exact identity fixes it up to V, and V is scale free, so every
  such mechanism gives a constant c. The origin-localized limit (c = 2b = 2.415, which would match the large-x
  data) is excluded: it needs W(t,H) to drop from bH to 0 as soon as t > 0, while the exact -J/2 term makes
  W(t,H) continuous in t/H.
* zeta zeros (random phase, dilation averaged): scale free, +0.0924, already inside c_win.
* Second-order terms (products of two pair excesses): O(x) in the window model (the excess is O(1/d) only on
  pairs near the origin), negligible against x^2. (In X16's uniform model they are O(x^2); one more reason the
  uniform form is not self-consistent.)
* Three-point and diagonal terms: negligible (relative excess 3 eps on T3 D, D exact from data).
* Prime powers: a b/sqrt(x) term decays; the measured shortfall below c_win grows from about 0.2 (2^20) to
  0.7 (2^28-2^29).

## 5. Moduli (heuristic, not finished)

The same identity holds per residue class: pairs with q | d inside [0, H] number (sum_a psi(H; q, a)^2 - sum
Lambda^2)/2. With the HL sum sum_{q|h} S(h)(H - h) = H^2/(2 phi(q)) - (H/2) log(H/q) - (H/2)(2b - 1 + sigma_q),
sigma_q = sum_{p|q} log p/(p-1) (derived here by the same Ramanujan-sum bookkeeping as for q = 1; Friedlander-
Goldston type), the excess on pairs with q | d is

    W_q(0,H) = H (b - (1/2) log q + (1/2) sigma_q) + (1/2) sum_a Var Delta_a(H).

q = 3: arithmetic part 0.933 H, against 0.604 H if the excess were proportional to S(d). The -(1/2) H log q is
cancelled in W_q by the L-function zeros ((1/2) sum_a Var ~ (1/2) H log q), but the two pieces have different
window shapes (constant-per-window: weight 3 per unit; smooth modulation: weight 4 per unit), so their 4-point
contributions do not cancel: the net grows with the number of moduli, i.e. with log x, with a POSITIVE sign
(this is X15's K(Q0) growth). Within pairwise additivity this pushes c up with x, the wrong direction.

## 6. Status

Rigorous: the window identity; J; the inclusion-exclusion for the parallelogram; the MS reproduction by the
diagonal zero sum (numerical). Heuristic: pairwise additivity of the 4-point excess; dilation averaging of the
zeros (the realized value fluctuates: X15's dev); sect. 5 entirely.
