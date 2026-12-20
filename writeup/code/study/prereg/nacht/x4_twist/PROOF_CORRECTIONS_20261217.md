# Corrections to PROOF.md from referee X6 (2026-12-17). PROOF.md itself is left unchanged.

1. C3 depends on W9b's G_q = L_BT, which is unproved. Restate with n = L_BT(m) = min_i floor(l(p^i m)/(q-1)):
   for r <= 2, NP = TP iff S_{L_BT(k)}(k)(theta) * S_{L_BT(j)}(j)(theta) != 0, unconditionally (Theorem 1 gives
   S_n(k)(theta) = 0 for n > L_BT; for even characters read Z_P as W9b's "-(sum of S_i, i > n)" form).
   G_q = L_BT itself: 0 mismatches in X6's packing check (q = 4, 8, 9, 16, 25, 27, small d), still unproved.
2. Global sign at q = 2: fixed by the comparison conventions, hence the same for all q; carry it over from the q > 2
   mod-p check instead of deferring to W8a/Shiomi.
3. Step 2: replace "twisting" by the integer trace identity for elements of Z[G][Frob] in End(Jac).
4. Empirical, not proved: "the observed 1/2 cases are exactly the interior failures" (C4); "no norm failure at all"
   for the other characters at q = 19, d = 3 (C6). C6 for r = 2, 3 is a sketch, checked only via LAWS_3.
Verdicts: Theorem 1, C1, C2, C4, C5 PROVED; C3 PROVED WITH FIXABLE GAP; C6 PROVED for q = p. Theorem 1 is an
instance of the known Newton >= mu-ordinary inequality (Rapoport-Richartz, Moonen, Wedhorn, Li-Mantovan-Pries-Tang);
new is the signature computation f(m) = a(m) for the Carlitz cyclotomic curve. Independent checks: Bouw formula
2,020/2,020 eigenspaces; ~167,000 (P, orbit) pairs, 0 violations; C6 8,094/8,094.

Addendum 10:28 UTC: G_q = L_BT is now PROVED for all q = p^r, d, m (x7_packing/PROOF.md: removal/fusion induction
with the cyclic carry recurrence U_{j-1} = p U_j - c_j; I checked each step by hand). Item 1 is closed in either form.
