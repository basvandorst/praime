# h313 — can a *signed* counting argument prove K″?

Section 358 of `notes/GAP_25DEC.md`.

**Verdict (iii): every counting route is closed, the signed one included.**

Directive: §354 showed no counting argument bounding `|D_M|` can prove K″, and left open "a counting
argument that keeps the kernel's sign". This fork prices that route and tests the directive's
proposed mechanism (endpoint terms cancelling in mean square over an octave).

Two answers.

1. **The sign is worth a factor 1.95, not a power.** For an *upper* bound on the off-diagonal only
   the positive part of `D_M` is needed. Measured `rho+ = sum max(D_M,0)/sum|D_M|` = 0.5116, 0.5161,
   0.5118 and 0.5019 held out. The resulting bound still exceeds the target by `~|N|/M = Y^(1/2)/M`,
   so counting proves K″ only for `M >~ |N|`, where §355 already measured `R_oct -> 1`.
2. **The step is the whole story — and my registered test picked the wrong one.** With the
   Farey-rounded step `-j/k` (the one K's weight encodes) the model and residual are each `~20x` the
   target and cancel to the measured 1.4. With the exact `-beta = -{Y/x^2}` the model is *faithful*
   at the octaves carrying the weight (`r_G/r_T` = 0.62, 2.10, 0.89 at `m ~ 1500`). Unregistered,
   three scales, rising ratio at `(128,256]` — a target (K''', with no `k`, no `j`, no `w`), not a
   finding. Closing my own owed item before committing is what surfaced it.

Side result: §354's `|N|^2(1+ln M)` is the *envelope* `sum min(M,1/(2||t||))`, not `sum|D_M|`.
The true law is `|N|^2[(2/pi^2) ln(4M/pi) + 0.74]`, log coefficient derived, constant fitted;
it predicts the held-out value to 1.7 %.

Files: `pl.py` (own per-x implementation), `valid.py`, `probe.py`, `main.py`, `oct.py`, `diag.py`,
`lowm.py`, `heldout.py`, `PREDICTION.txt`, `REGISTERED.sha256`, `VERDICT_BEFORE_HELDOUT.txt`,
`main.json`, `oct.json`, `diag.json`, `lowm.json`, `heldout.json`.
