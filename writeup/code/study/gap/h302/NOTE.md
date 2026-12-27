# h302 — Is Hypothesis K true?

Section **347** of `../../notes/GAP_25DEC.md`. Registered 19:09:31 UTC 27 Dec 2026
(`PREDICTION.txt`, sha256 in `REGISTERED.sha256`); held-out verdict hashed 19:16:04 UTC
(`VERDICT_BEFORE_HELDOUT.txt`) before the `Y = 10^12` run. Seed 4410271, my own.

## The object

Hypothesis K (§328 item 1) bounds

    | sum_{k1<k<=K0} sum*_{j mod k} sum_n w_{m,k}(j;n) e(2m sqrt(Y(nk+j)/k)) | << |m|^{-d} Y^{1/3-d}

for **every** `Y`, **every** top-of-band block and **every** `m != 0`. By §324's mechanism
paragraph `w_{m,k}(j) = sum_{x in I} e(-m j x / k)`, so the left side, with `w` and the phase
recombined, is exactly the true `m`-th harmonic of the narrow-passage sum

    T_m = sum_{x in N} e(m u_x),     N = narrow-passage x's,  u_x = the sawtooth argument.

Testing `T_m` is implementation-independent and does not require rebuilding the jet expansion.

## Files

- `xlevel.py` — my own x-level implementation of h280/`passlib.py`'s definitions, returning per-`x`
  `u` and the narrow mask (passlib aggregates them away). `T(d,m)` is `|T_m|`.
- `p1.py`, `p1.json` — machinery check. passlib reproduces **all eight** of h180's figures; my
  x-level code reproduces passlib's `npass`, narrow count, narrow net and `sum|B|` exactly.
- `main.py`, `main.json` — `|T_m|` for `m = 1..2000` at three random `Y` each at `1e9`, `1e10`;
  generic vs `k|m` medians; `W = sum |T_m|/(pi m)`.
- `mech.py`, `mech.json` — does the geometric-sum model (K's own weight) govern the passage sums?
- `blocks.py`, `blocks.json` — block quantifier (P6), `Y` quantifier (P7), and `m*`.
- `heldout.py`, `heldout.json` — held-out `Y = 10^12`.
- `valid.py`, `valid.json` — independent validation: the harmonics rebuild passlib's narrow net.

## Verdict

**(ii) K is refuted as stated — twice — and point 48 survives the repair.**
The data show square-root cancellation **in x**, not decay **in m**.
