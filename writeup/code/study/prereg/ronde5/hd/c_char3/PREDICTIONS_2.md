# Agent C, second registration (2026-12-16, after the F3 census of degrees 2..6, before reading degree 8 or q = 5)

Seen before writing this: full tables for q = 3, e = 2..6. Also seen, by accident, from a directory listing:
the degree-7 pair file is empty (0 bytes), so degree 7 has no rational pair and no rational zero at all; and
the degree-8 pair file was non-empty (size only, no content). Degree 7 is therefore NOT a test of anything
below. Tests: q = 3, e = 8 (full census, running) and q = 5, e = 2..5 (not started).

Training facts that drove this (e <= 6, q = 3): C1 already refuted at e = 5 by (5,22) (60 characters, ratio
zeta_3, all order-22 characters on the six primes t^5 - t +- 1 and their translates); C2 refuted at e = 4 by
(4,20) (every one of the 144 characters has a pair: zeta_3 on the six primes with zero t^2 coefficient, zeta_5
on the other twelve, mod-5 pattern in j as in the F2 golden law); C3 refuted at e = 6 by denominator 3 in the
lift classes (6,13) and (6,26); escape classes (X) have no pair at all; C5 confirmed exactly.

Notation: i(m) = phi(m) / ord_m(q), the index of <q> in (Z/m)^*.

## Rules

* **D1 (index support):** a non-lift character has a rational pair only if i(m) <= 2. Concretely: q = 3,
  e = 8: every non-lift class except m = 32 (i = 2) has none, including the escape classes 41 and 82
  (i = 5). q = 5: e = 3 (31, 62, 124) none; e = 4 all non-lift classes except m = 16 (i = 2) and the
  i = 1 classes have none, in particular 13 and 26 (i = 3, escape) and 39, 52, 78 (i = 6); e = 5 all
  non-lift classes except 11 and 22 (i = 2) have none.
* **D2 (denominators with the characteristic):** for lift characters every denominator divides
  lcm(2, p) m (e/k): 6 m (e/k) over F3, 10 m (e/k) over F5.
* **D3 (C4 again):** at q = 3, e = 8, at least 10 percent of lift characters have a rational pair
  (training: 62 percent at e = 4, 18 percent at e = 6).
* **D4 (golden analogue is degree-2 only):** whole classes in which every character has a pair (like (4,8)
  and (4,20)) occur only where L/(1-u) or L has exactly two zeros. At q = 3, e = 8 no class has every
  character with a pair.

## Priors

* (8,32) has at least one rational pair: 0.5.
* q = 5, e = 5: (5,11) or (5,22) has a pair: 0.5.
* D1: 0.6. D2: 0.55. D3: 0.5. D4: 0.7.
