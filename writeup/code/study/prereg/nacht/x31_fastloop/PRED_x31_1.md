# PRED_x31_1 (angle A, F2[t] cell profile at fresh degrees) frozen before any prof2 run at n >= 20

Fresh data: prof2 at n = 20, 21, 22, 23, 24 (cell-resolved four-point counts F(j,k) never computed at these n;
dev was n = 10..19). Code frozen: prof2.c, an2.py, an3.py (hashes below in the .sha256 file).

Prediction (PAIR LINES model of DESIGN_A.md): the four-point excess over HL4 is the sum over the three pairings of
the S-weighted pair sum rule, cell by cell.

Rules, each evaluated at every n in {20,21,22,23,24}:
* G (gate): gateF = 0 and gateA = 0 exactly, |gateQ4| < 1e-12. A gate failure voids the run (code bug), no verdict.
* P1a: |r3_tot| = |c_tot - 3 clin_tot| < 0.22 (3 x the E_rest noise 4.81/n^2 of w4b in c units; dev rms 0.068
  at n = 16..19). PASS = all five.
* P1b: Vline/Vflat < 0.03 over all cells (dev 0.043, 0.009, 0.007, 0.0044 at n = 16..19). PASS = all five.
* P1c: top block (j >= m-3, k >= j-3): Vline_t/Vflat_t < 0.05 (dev 0.027, 0.008, 0.025, 0.009). PASS = all five.
* Reported without verdict: c_tot, clin_tot (kappa_sr was already known for n <= 28, so not blind), cq profile.
Overall PASS = P1a and P1b and P1c. FLAT-only (no pair-line structure) would give Vline/Vflat of order 1.
