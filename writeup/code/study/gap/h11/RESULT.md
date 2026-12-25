# X_G: the near-divisor count as a point count; interim result (fork gapH11, loops 269-270, 25 Dec 2026, 10:51-11:20 UTC)

Stopped on the coordinator's request at 11:17 before the long sequences (r <= 15, n = 7, 8) finished; those runs are marked.

## 1. The variety (proved; DERIVATION.md section 1)
X_G = {C = x^L + c_{L-1}x^{L-1} + ... + c_0 : coefficients k..L-1 of (G mod C) vanish} in A^L, cut out by L - k equations of
degree <= n - L + 1 in the c's; ND_L(G) = #X_G(F_q), and #X_G(F_{q^r}) is the near-divisor count of the base-changed window.
dim X_G = k = log_q h (the window exponent): J(r) = q^{rk} + E(r) in every computed case. For k = 1 X_G is a curve (L = 2: a
plane curve of degree <= n - 1); for k = 2 a surface.

## 2. Data (q = 2; two independent routes agree on 1430 values, 0 mismatches; (C,Q)-enumeration check 60 values, 0 mismatches)
B = order of the exact minimal recurrence of E(r) = number of Frobenius eigenvalues with nonzero coefficient; "resolved" means
the sequence had at least 2B + 2 terms. Weight w: |alpha| = q^{w/2}.

| (n,k,L) | classes run / all | r max | resolved | B (resolved) | weights seen in resolved fits | weight-1 count (2 x genus), max resolved |
|---|---|---|---|---|---|---|
| (4,1,2) | 8/8 | 13 | 8 | 0-2 | 2 only (extra components) | 0 |
| (5,1,2) | 16/16 | 13 | 16 | 1-3 | 2, 1, 0 | 2 |
| (6,1,2) | 32/32 | 11 | 32 | 1-5 | 2, 1, 0 | 4 |
| (6,1,3) | 32/32 (a), 16 (b) | 7 (a), 11 (b) | 9/16 (b) | 3-4 | 2, 1, 0 | 2 (7 classes unresolved, B >= 6) |
| (6,2,3) | 16/16 | 7 | 12 | 0-2 | 4, 2 (components); unresolved 4 classes show 3 | - (surface) |
| (7,1,2) | 64/64 (a), 16 (b) | 11 | 2/16 (b) | 4 | 2, 0 and 1, 0 | 2 resolved; 14 classes B >= 6 unresolved |
| (7,1,3) | 64 (a), 16 (b) | 7, 11 | 0 | - | - | unresolved (B >= 5 in all 16) |
| (7,2,3) | 32/32 | 7 | 32 | 0-2 | 4, 2 | - |
| (8,1,2) | 128 (a), 16 (b) | 11 | 2/16 (b) | 0 | - | 14 classes B >= 6 unresolved |
| (8,1,3) | 128 (a), 16 (b) | 7, 11 | 1/16 | 0 | - | 15 unresolved |
| (8,1,4) | 128 (a), 16 (b) | 5, 11 | 4/16 | 0-4 | 2, 1, 0 | 2 resolved; 12 unresolved |
| (8,2,3) | 64 (a), 16 (b) | 7, 6 | 6/16 (b) | 0-2 | 2 | - |
| (8,2,4) | 64 (a), 16 (b) | 5, 6 | 3/16 | 0-2 | 4, 2 | - |
| (8,3,4) | 32 (a), 6 (b) | 5, 4 | 5/6 | 0 | 6, 4 in the one unresolved | - |

NOT FINISHED: the r <= 15 sequences for (7,1,2), (8,1,2) (run3.py, killed at 11:17), and every class marked unresolved.

Observations on the resolved fits (computed):
- All eigenvalues in resolved fits have integer weight exactly (|alpha| = 1, sqrt 2, 2 for curves; 2, 2 sqrt 2, 4 for surfaces):
  pure weights; weight 2k eigenvalues are extra k-dimensional components (e.g. J(r) alternating 2^r, 3 x 2^r: components
  defined over F_4). Non-integer weights appear only in unresolved fits and are artefacts of an under-determined recurrence.
- Curves (k = 1), L = 2: the weight-1 count (twice the genus of the normalisation) is 0, 2, 4 for n = 4, 5, 6, far below the
  plane-curve bound (n-2)(n-3) = 2, 6, 12; at n = 7, 8 it is at least 4 in most classes and not resolved.
- Surfaces (k = 2): in every resolved class the only eigenvalues are component terms (weights 4, 2); H^3-type eigenvalues
  (weight 3) appear only in unresolved fits of (6,2,3).

## 3. Interim verdict
Proved: the core of the F_q[t] window parity is the cohomology of an explicit dimension-k variety X_G cut out by L - k
equations in L variables; its point counts over extensions are the near-divisor counts of the base-changed windows.
Computed: the error term is pure of integer weight in every resolved case; the number B of eigenvalues grows with n at
fixed L (0, 2, 4 at L = 2, n = 4, 5, 6) and is not resolved for n >= 7, so the question "B polynomial or exponential in n"
is open on this data. What the formulation shows regardless of B (derived): computing #X_G(F_q) through its cohomology costs,
with the known algorithms (Lauder-Wan, Harvey), a quantity exponential in the number of variables L, and L is the degree of C,
up to n/2; getting the zeta function from extension counts costs q^{rk} per count for r up to 2B + 1. So a small B does not
lower the cost below q^L by any known method: the wall here is the ambient dimension L of the variety, not its Betti number.
The data do not exclude polynomial B; they do not deliver an algorithm.
Classical: Weil conjectures, Grothendieck-Lefschetz, Berlekamp-Massey, squarefree/DDF factorisation, Lauder-Wan/Harvey.
Ours (no prior-art search): the identification of ND_L with #X_G and its dimension, the two-route point counts, the weight census.
