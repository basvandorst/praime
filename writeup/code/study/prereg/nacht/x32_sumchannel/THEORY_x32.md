# X32 theory (main session, Fable 5.2), written 2026-12-18 before opening any band or wide-range c table

Honest status of what I had seen when writing this: X23's six c_corr values (1.4e8..4e8), the reviewer's coarse
c_eff quotes (4.1 at 2^10, 3.5 at 2^16, 3.1 at 2^22, 2.6 at 3e8), X18's number c_win = 3.3685, X28's K_th formula
and totals. I had NOT opened X15's training table, X29's fresh results, or X31's F3/F5 files.

## Setup
f = Lambda on odd n <= x, R(h) = sum f(n)f(n+h), E = R - S(h)(x-h), kappa D = sum_h E^2 = D(1 + T3 + T4) + c W1,
W1 = 2 sum S(h)^2 (x-h) = 2 x^2 prod_{p>2}(1 + 1/(p-1)^3) (identity checked by hand: E[S^2] = 4 prod(1+1/(p-1)^3)).

## Claim 1: the excess is "truth minus HL" of a linear functional, mode by mode
Write f = mean + phi. In E(h)^2 the terms phi(n) phi(m) x E_HL[f(n+-h) f(m+-h)] couple the two-point function of
phi at long range (relative size 1/x) to the partner pair. HL four-point main terms (T4) use the HL two-point
function there. The true long-range two-point function differs coherently at O(1/x): for the trivial character it is
pinned by psi(x) ~ x, for chi mod q by the zeros of L(s,chi). So
  c W1 = sum over primitive chi (all conductors) w_chi x^2 [S_true(chi) - S_HL(chi)],
S = integral over u = h/x of Var[A + chi(-1) B]/x, A = P_chi(x-h), B = P_chi(x) - P_chi(h).
* S_true: X28's closed forms. Even: 2Z - T. Odd: 2R(2) - Z + T. Zeta: 2(2 + gamma - log 4pi) = 0.0924.
* S_HL (derived here from the twisted singular series, windows >> q): Var_HL of a window of length H is
  H(log n - log H + log q - (gamma + log 2pi - 1)); with F(t) = t log t and beta = log q - gamma - log 2pi:
  S_HL = beta(1 + s/2) + 1/2 - s(1 - log 2)/2, s = chi(-1). For zeta (q = 1, s = +1): -3.2761.
* weights in c units: zeta-type (all principal) 1; primitive chi mod q*: prod_{p|q*} p/((p-1)^3 + 1).
  Check: reproduces X28's K(6) - K(2) = 0.1899 (0.0231 + 0.1668).

## Claim 2: the zeta mode alone gives c = 0.0924 + 3.2761 = 3.3685 (this is X18's c_win; X18/X16 stopped here)

## Claim 3 (new): the non-principal characters do not cancel; the sum over conductors diverges logarithmically
For large q, averaging over characters: single-window parts of truth and HL agree (Hooley), but the CROSS term
A x conj(B) x chi(-1) differs by exactly 1 - 2 log 2 = -0.3863 per character:
  truth cross - HL cross = 1 - 2 log 2 for both parities (digamma values at 1/2, 1, 3/2 and the Abel sums
  J_0 = -log 2 - gamma/2 - 1/2, J_1 = -log 2 - gamma/2 + 1/2 of the sech term).
Real-space meaning (independent derivation, agrees exactly): the cross term weights pairs (n, m) by a function of
the SUM n + m (the partner pair n+h, m-h has the same sum). Organised by sums N = n + m, the count is a Goldbach
count with singular series S(N); sum_{N <= Y, q | N} (Y - N) S(N) = Y^2/(2 phi(q)) - (Y/2) log Y + c_q Y for every q,
and the window geometry gives -(x/2)[F(2-u) + F(u)], whose u-integral is -(x/2)(2 log 2 - 1) = -0.1931 x per modulus.
HL four-point singular series depend on differences only and miss this sum-channel term.
Sum over conductors q <= Q with the weights: sum_q prod p(p-2)/((p-1)^3+1) ~ C2 log Q, C2 = 1/(2 prod(1+1/(p-1)^3))
= 0.4346. The sum-channel term needs many multiples of q below x, so Q is proportional to x.

## Prediction
c(x) = A - lambda ln x + o(1), lambda = (2 log 2 - 1) / (2 prod_{p>2}(1 + 1/(p-1)^3)) = 0.1679.
c is not a constant; in kappa this is a term of relative order 1/log x, like T3.
A is not derived here (needs the cutoff constant and the convergent O(1) parts).
Over F2[t]: n + m = n - m, there is no separate sum channel, c is constant (measured: exactly 3).
Over F_q[t], q odd: a sum channel exists if f is supported on monic irreducibles only (then odd characters see it).

## Heuristic steps (not proved)
Mean-field (Wick-type) coupling; log-average over x for the zero sums; HL-side closed form assumes windows >> q;
cutoff Q ~ x asserted from the real-space sum, constant not computed.
