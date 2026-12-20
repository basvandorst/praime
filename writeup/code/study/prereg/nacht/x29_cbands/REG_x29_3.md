# X29 registration 3 (dated 2026-12-18): a data-suggested localisation, tested only on fresh x not yet computed

Time = mtime of REG_x29_3.sha256. Nothing in REG_x29.md or REG_x29_2.md changes; their verdicts stand as registered.

## Why (honest origin)

This hypothesis was suggested by data I have seen: the development set (x <= 2^24) and ONE fresh x (220000000,
interim output of the frozen pipeline). In both, the decline of c sits in B1-B3 and not in B4 (2.2e8: Delta_4 =
+0.06 +- 0.21 while the W1-weighted drop is -0.30; per-band fits over the 9 calibration x give slope ~0 in B4).
A geometric reading: B4 is exactly theta >= 1/2, the zone where the n-ranges [0, x-h] and [h, x] do not overlap, so no
four-point tuple (n, n+h, m, m+h) can have m near n+h (the three-point coincidence m = n+h, T3, is identically zero
there, and so are all near-coincidence configurations with a short cross pair (n+h, m)). Hypothesis T3ZONE: the
x-dependent part of c lives only where near-coincident cross pairs exist.

## Test set (no data of any kind exists at these x at registration)

130000000, 170000000, 460000000 (REG_x29 queue), 240000000, 150000000, 190000000 (REG_x29_2 queue), whichever complete.
EXCLUDED: 220000000 (seen) and 280000000 (its data run may complete while this is written; excluded to be safe).

## Shapes added (shapes3.json; W1-weighted mean 1)

* OVL: Delta c(theta) ~ (1 - 2 theta)_+ / (1 - theta) (decline proportional to the overlap length x - 2h relative to x - h):
  1.867, 1.490, 0.718, 0.000
* STEP: constant for theta < 1/2, zero above: 1.333, 1.333, 1.333, 0.000
* LOGTH: ~ log(1/theta) (a log(h)/log(x)-type correction): 2.075, 1.089, 0.647, 0.280
Families for R3b: the five of REG_x29 plus T3ZONE {OVL, STEP} and LOGTH {LOGTH}.

## Rules (verdict29_3.py = verdict29.py with the test-set x list, the added shapes/families, R3a, output verdicts29_3.txt)

* R3a (sharp): Delta_4 pooled over the test set. PASS ("B4 does not decline") if |Delta_4| / sigma < 2.58.
  Under EVEN the expected Delta_4 is the full drop (about -0.36, about 3.4 sigma for 6 x), under PROP about -0.24.
* R3b: R2 machinery over all 11 shapes and 7 families, same thresholds (REJECTED if chi2 > 11.34; a family is
  SUPPORTED if it beats every other family by dchi2 >= 4, else UNDECIDED).
* Expected noise-free separations (drop -0.36, 6 x): T3ZONE true gives dchi2 about 16 vs EVEN, 7-8 vs PROP,
  2-6 vs SLOPE, 2 vs LOGTH; so R3b is likely UNDECIDED between T3ZONE, SLOPE and LOGTH even if T3ZONE is right.
  R3a is the sharp part.

Hashes in REG_x29_3.sha256 (this file, verdict29_3.py, shapes3.json).
