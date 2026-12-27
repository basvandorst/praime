# h317 — section 362: is "paying Theta(l) to resolve a 1/M window" a theorem?

Verdict: **no, and not true as stated.** Two-thirds of section 360's widened reading is wrong.

1. The window width is not paid for. Per-piece OLS slope of log H_min on log M over M = 4..128
   at fixed l is +0.078 and -0.081 — zero. My registered ratio clause (P2) failed because I
   derived its band from grid spacing and omitted the crossing-point noise that dominates it;
   the slope is the right statistic and it confirms M-independence.
2. Theta(l) is not a floor. Section 338's wrap classes make r_t an exact polynomial on each of
   l^2/x0 intervals (0 exceptions, class count matching l^2/x0 to three digits, O(1) indicator
   runs per class), so Delta is resolved per piece in Theta(Y^(1/6)) — a factor Y^(1/6) below l.
   Summed over the band this is the familiar Y^(1/3), so the barrier stands and the pattern is
   empty: seven methods reach Y^(1/3) and none beats it.
3. What survives, derived and measured in one method class: summing harmonics to pin the exact
   integer costs H_min = Theta(l/eps^2), from rms(tail_H) = (alpha/pi) sqrt(3 l/H).
   eps-exponent measured -2.07+-0.29, -1.84+-0.34, held out -2.69+-0.26, -1.73+-0.24 (derived -2).
4. Provability: the information argument fails (Delta is one integer, O(log l) bits) and the
   pigeonhole/edge-count argument fails (Gibbs errors cancel across t, 321). Both registered in
   advance. The derivation's lower-bound direction needs no super-square-root cancellation in
   the tail — unproved, and the OPPOSITE of K'' rather than an instance of it.
5. It is a fifth form of "the rule creates the hardness" (305, 306, 307, 311), the first with a
   rate: eps^-2. But it is method-relative, which is why 338 escapes it.

Files: core.py (piece, harmonics, KD, H_min), valid.py (reproduces 316/360 before registering),
main.py (P1-P5), width.py (M-scaling), tol.py (eps-exponent), cheap.py (P6 forced interval),
wrap.py (the decisive wrap-class run, unregistered), heldout.py.
Registered 20:53:19 UTC; verdict hashed 20:58 UTC before the held-out Y = 10^9 and the
seed-317 random Y = 2 085 120 929.

Clauses: P3, P7 hold; P1 (letter, defective statistic 360 had flagged), P2 (band, hypothesis
survives), P4 (falsifier met, rho_s = -0.235), P5 (falsifier met — the first-piece anomaly is
NOT elevated harmonics, so 360's item stays owed), P6 (letter, my own off-by-one) fail.
Held out: H2 holds; H1 and H3 fail exactly as recorded before the run.

Provenance note: valid.py's dump `valid.json` is absent from the folder — the validation figures
quoted in SECTION.md section 0 are transcribed from its console output, and every one of them is
independently recomputed by main.py, whose dump `main_1000000_10000000_100000000.json` IS
committed (alpha, H_min/l and the pooled per-piece pairs at the same three scales).
