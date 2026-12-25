# gapH35: how far the zeta-function mechanism reaches (field of definition of the window)

Loops 383-388. Scratch only. Builds on GAP_25DEC.md section 55 (gapH29: windows defined over F_q have
polylog(h) parity over F_{q^r} through the zeta functions of the tower varieties Y, Z) and section 27
(generic windows over F_Q cost min(h, Q^L, Q^m)).

Setting (q = 2 throughout). G monic of degree n = 6 with coefficients in F_{2^d}; window over
F_{2^r}, d | r, r = d j: W = {G + c : c in F_{2^r}} (k = 1, h = 2^r). Tower identity (section 55, proved):
PP(W) = (#Y(W) - #Z(W))/2 mod 2, Y, Z the ordered tuple sets u_1^2 u_2^4 ... a b in W and u_1^2 u_2^4 ... a^2 in W.

## 1. Theorem (field of definition)

**Claim** (proved parts: (a), (b), (d); computed: the orders B). Let G have coefficients generating
F_{2^d} (d minimal). Then:

(a) For every j >= 1 the sets Y_j, Z_j over F_{2^{dj}} are the F_{2^{dj}}-points of affine varieties
Y, Z defined over F_{2^d} (the equations are polynomial identities in the coefficients of the tuple
with coefficients those of G). Hence N(j) = #Y(F_{2^{dj}}) - #Z(F_{2^{dj}}) is a finite signed sum of
j-th powers of Weil numbers over F_{2^d} (Grothendieck-Lefschetz) and satisfies an integer linear
recurrence in j of some order B = B(G). PP(j) likewise (Chebotarev for the pencil G(x) - c; section 55).

(b) The recurrence is determined by its first 2B terms (Berlekamp-Massey), i.e. by the counts over
F_{2^{dj}} for j <= 2B, each costing 2^{dj} (enumeration; the window is the whole set of c). Total
precomputation about 2^{2 B d} (dominated by the last term), after which N(j), PP(j) cost O(B^3 log j)
for any j (companion-matrix power), i.e. polylog(h) with h = 2^{dj}.

(c) B is a geometric invariant of the variety, so it does not grow with d for a fixed "shape" of G
(the equations are the same up to the field of the coefficients); what grows with d is the SIZE of the
base counts, 2^{dj}. So the cost law is

    C_zeta(d, r) = 2^{2 B d} + O(B^3 log r)   versus   C_enum(r) = 2^r   (direct enumeration of the window),

and the zeta route wins iff r > 2 B d (up to the constant in the exponent). With B ~ 5 (measured, below):
d = 1 needs r > 10 (section 55: base counts to r = 13, predictions verified to r = 20); d = 2 needs r > 20
(base counts to j = 11, r = 22, predictions from r = 24); d = 3 needs r > 30 (base counts to j = 10, 8^10 = 2^30
elements: beyond this machine); d = r (generic): the precomputation 2^{2Br} exceeds enumeration 2^r by a
factor 2^{(2B - 1) r}: the mechanism gives nothing, which is section 27's statement.

(d) Galois descent to F_2 adds nothing: the union of the d Frobenius-conjugate windows is a variety over
F_2 whose F_{2^r}-points are empty unless d | r and then d copies; its recurrence in r has order <= dB
(eigenvalues the d-th roots of the F_{2^d}-eigenvalues), and the conjugate windows have equal parities
(Frobenius preserves degree and irreducibility). Working over F_{2^d} directly is the same computation.

(e) Density: among all windows over F_{2^r} with n - k fixed coefficients, those with coefficients in
F_{2^d} are a fraction 2^{(d - r)(n - k)}. For n - k = 5 and r = 20, d = 2: 2^{-90}. The cheap family has
measure zero in the limit.

## 2. Data

Sequences: seq_d{d}_{spec}.json (N = #Y - #Z, PP = prime powers = irreducibles here, bad = per-element
identity failures, all 0). Specs: C = x^6 + x^5 + zeta x + 1, D = x^6 + zeta x^3 + x, F = x^6 + zeta x^5 + x^3 + 1,
zeta = g^((Q-1)/(2^d-1)) a primitive (2^d - 1)-th root of unity in F_{2^{dj}} (Galois conjugates give equal counts:
zdep.py, zdep12.py).

Measured (bad = 0 everywhere):

| d | spec | j (r) range | N(j) | PP(j) | BM order at the last prefix | status |
|---|---|---|---|---|---|---|
| 1 | h29's three G | r <= 13, verified to 20 | - | - | 4-6 / 4-5 | section 55 |
| 2 | A (x^6 + zeta x + 1) | j = 1..6, verified j = 7, 8, 9 | 8*2^r - 4 | 0 | 2 / 0 | registered 3/3 |
| 2 | C (x^6 + x^5 + zeta x + 1) | j = 1..11 (2^22 elements at j = 11, 674 s) | 30, 152, 414, 1768, 6996, 29336, 115950, 455368, 1838004, 7339108, 29372670 | 1, 0, 15, 32, 162, 576, 2773, 11328, 43794, 172202, 698523 | 6 / 6, profile 1,1,2,2,3,3,4,4,5,5,6: NOT stabilised | B >= 6; no Weil-factor fit of degree <= 9 |
| 2 | D (x^6 + zeta x^3 + x) | j = 1..9 | 24, 104, 462, 1760, 7232, 28556, 114558, 458240, 1836044 | 0, 4, 15, 32, 180, 696, 2653, 10912, 43524 | 5 / 5, not stabilised | B >= 5 |
| 3 | A | j = 1..5 (r = 3..15) | 6*2^r - 2 (odd r), 8*2^r - 4 (even r) | (2^r + 1)/3 (odd r), 0 (even r) | - | = section 55's closed form for x^6 + x + 1 |
| 3 | C, F | j = 1..6 (r <= 18) | ... | ... | 3 / 3 (6 terms) | nothing determinable |

Verification of spec A at j = 7, 8, 9: N = 131068, 524284, 2097148 (predicted 131068, 524284, 2097148 in PREDICTION.txt's corrected
clause P1; the verify script's printed N_pred column used the uncorrected formula and is off by one index), PP = 0, bad = 0: P1-P3 pass.

## 2b. Correction: field of definition modulo the affine group

Spec A is NOT a genuine F_4-window: x -> lambda x with lambda^5 = zeta carries {x^6 + zeta x + c} onto {x^6 + x + c'}
preserving factorisation types (equiv.py: the factorisation-type multisets at r = 6 coincide, lambda found). Every
element of order prime to 5 is a 5th power, so zeta_3 and zeta_7 are removable at every r: spec A over F_4 and over F_8
has exactly section 55's counts for x^6 + x + 1 (PP = (2^r + 1)/3 for odd r, 0 for even r; checked at r = 3, 9, 15 and
r = 2, ..., 18). That is why its recurrence has order 2 and why the registered prediction was easy.

Spec C has no affine image x -> lambda x + a (4032 maps at r = 6) with x^1..x^5 coefficients in F_2: genuinely defined
over F_4. Its recurrence has order >= 6 after 11 terms. So the right statement of the theorem uses the field of
definition of the window's orbit under the affine group x -> lambda x + a together with c-shifts: d_min = the smallest d
such that some affine image of G has its non-constant coefficients in F_{2^d}.

## 2c. What the d = 2 data show about the cost law

For spec C the base counts to j = 11 (r = 22) cost 674 s for the last term alone and did not determine the recurrence
(order still rising). To determine and check an order-B recurrence one needs 2B + 1 terms: with B >= 6 that is j >= 13,
i.e. 2^26 or more elements (hours). Meanwhile enumerating a single window at r = 22 costs the same 674 s. So for d = 2
the zeta route is already more expensive than enumeration at every r we can reach, exactly as the cost law
C_zeta = 2^{2Bd} + polylog versus C_enum = 2^r predicts: the crossover r > 2Bd is at r > 24 for B = 6, d = 2, and
the precomputation itself is 2^{24}. For d = 1 (section 55) the crossover was r > 10-12 and was passed (r = 14-20 verified).
For d = 3 the crossover would be r > 36 with a 2^{36} precomputation: out of reach. The 'cheap windows' are those with
d_min small, a family of density 2^{(d - r)(n - k)} in the windows over F_{2^r}; for generic windows (d_min = r) the
mechanism costs 2^{2Br} against 2^r: section 27 stands.

## 2d. Where B comes from (what is proved vs computed)

B = total Betti number of the tower varieties (Y, Z and their degree strata) is a geometric invariant: it does not
depend on the field of definition of G but on the shape of G (which coefficients are nonzero and their algebraic
relations). Section 35's data (B = 0-6 for n <= 8 over F_2) and today's (B >= 6 for spec C over F_4, order 2 for the
F_2-equivalent spec A) are consistent with that: the order depends on the window, not on d. Computed, not bounded.

## 3. Observation outside the directive

At r = 12 and r = 18 the windows for zeta of order 3 (F_4) and of order 7 (F_8) have identical (N, PP) for
both shapes C and D (zdep12.py: all 2 + 6 choices give (29336, 576) for C and (28556, 696) for D at r = 12;
at r = 18 the d = 2, j = 9 and d = 3, j = 6 runs agree: (1838004, 43794) for C), while at r = 6 they differ
(order 3: (414, 15); order 7: (424, 8) and (528, 12)). Not explained here; it suggests the counts depend on
zeta only through constant-field data of the pencil's splitting field, which coincide once r is divisible
by 12. Left for another loop.

## 4. Z-analogue

Z has no base change: a window (p, p + h] has one parameter. The natural mirror question, "is
PP(2^r, 2^r + 100] a linear recurrence in r", is answered by ztest.py: the sequence for r = 2..60 has
Berlekamp-Massey profile 1, 1, 2, 2, ..., 30 (order = half the length at every prefix: no recurrence of
bounded order), and by the prime number theorem its mean 100/(r ln 2) tends to 0, so it could only be a
recurrence if eventually zero. There is no Z-side "field of definition" of a window; section 55's
dictionary line stands: the F_q[t] polylog result is a statement about fibres of a variety over a small
field, a structure Z lacks.
