# CONJ_1 (X3, registered 2026-12-17 before testing on d >= 10)

Setting: q = 2, L monic of degree d, L(0) = 0, L' != 0, written L = E^2 + x A^2 (E(0) = 0). TB as in THEOREM.md,
Corollary TB (i). Formed from the per-A tables at d = 7 and d = 9 only (tb_peraA.py output, counts 0, 1, 2, 4).

C1 (affine fibres). For every fixed A, the set T(A) = {E : E^2 + x A^2 is TB} is empty or an affine F_2-subspace of the
   space of admissible E (closed under E1 + E2 + E3). In particular #T(A) is 0 or a power of 2.
C2 (odd d). For odd d every nonempty T(A) has #T(A) dividing 2^floor(a/2).

Test: every A for d = 10, 11, 12, 13, 14 (TB lists from tb_count.py seeds 1601/1602). PASS iff no exception.
