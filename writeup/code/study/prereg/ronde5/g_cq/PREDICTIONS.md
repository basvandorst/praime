# G: predictions, registered 2026-12-16 19:14 UTC

Written before any prime (irreducibility) data over F3 was computed in this directory. Only singular-series
sums (no prime data) were computed so far, to check the derivation (q4exact3.c, fcheck3.py: the exact
four-point sum Q4(n) at q = 3, n = 3..9, against the closed generating-function formula; the difference
falls 7.96, 4.56, 2.65, 1.34, 0.65, 0.31, 0.14, geometrically to 0).

Notation: q odd, I = I(n), base = I^2/q^n, every h != 0 of degree < n is admissible, nadm = q^n - 1,
kappa(n) = sum_h E(h)^2 / (nadm base), E = A - S(h) base. Under two-, three- and four-point Hardy-Littlewood:

    kappa(n) = kappa_inf(q) - c(q)/n + O(1/n^2)

## Registered numbers

* kappa_inf(q) = 1/2 for every odd q (in particular **kappa_inf(3) = 0.5**).
* c(q) = 3/2 + 1/(q-1) + sigma(q),  sigma(q) = sum_{N>=2} phi(N)/(q^(N-1) - 1).
* **c(3) = 2 + sigma(3) = 2.896597974080721** (sigma(3) = 0.896597974080721; checked against the direct
  prime-degree sum -Lambda_1 to 1e-15).
* q = 2 specialisation (char 2: three double-pole degenerate lines, multiplicity 2, m = n - 2):
  kappa_inf = 4, c = 4 (3 + 2/(q-1) + 2 sigma(2)) = 20 + 16 Sigma = 39.665424459070, Sigma = sigma(2)/2.
  Unified form: c(q)/kappa_inf(q) = 3 + 2/(q-1) + 2 sigma(q) for q = 2 and every odd q.
* c(5) = 2.106966621818711, c(7) = 1.882690659951106, c(9) = 1.778403158723451, c(q) -> 3/2 as q -> inf.

## G3 pass rule (as registered in PREREG.md, with the numbers filled in)

PASS iff at each of the largest three n measured:  | n (kappa_meas(n) - 0.5) + 2.896597974 | <= 150/n.

Equivalently kappa_meas(n) in [0.5 - (2.896598 + 150/n)/n, 0.5 - (2.896598 - 150/n)/n]:

| n | two-term kappa | allowed interval |
|---|---|---|
| 12 | 0.258617 | [-0.783, 1.300] |
| 13 | 0.277185 | [-0.611, 1.165] |
| 14 | 0.293100 | [-0.472, 1.058] |
| 15 | 0.306893 | [-0.360, 0.974] |
| 16 | 0.318963 | [-0.267, 0.905] |

(The registered tolerance is loose; the sharper statements below are not part of the pass rule.)

## Sharper, not part of the pass rule

Divisor-side 1/n^2 piece, derived (constants of the two generating functions):
d2_div = -(C + 2 C_D) = -3.7320860312501 with C = 1.2274613020201, C_D = 1.2523123646150, so

    kappa_div(n) = 0.5 - 2.8965979741/n - 3.7320860313/n^2.

Not derived, and expected at the same 1/n^2 order: the S-weighted cross term -2 sum_h S E / nadm
(the Keating-Rudnick AP variance, measured by the engine) and the four-point conjecture's own bias
(ronde4 F3: +210/n^2 at q = 2). The exact finite-n value of everything derived (no cross term, no HL error):

| n | 10 | 11 | 12 | 13 | 14 | 15 | 16 |
|---|---|---|---|---|---|---|---|
| kappa_HLdiv | 0.180022 | 0.205832 | 0.235079 | 0.255099 | 0.274747 | 0.290331 | 0.304605 |

Expected sign: kappa_meas below 1/2 and rising, from below (c > 0).

## Engine validation identities to be checked before trusting the measurement

* sum_{h != 0} A(h) = I(I-1) exactly.
* sum_{h != 0} S(h) = q^n - q^n/I - q/(q-1) + O(q^(n/2)), and sum_h E = (q/(q-1)) base = 1.5 base to the same order.
* A(h) = A(-h) for every h.
