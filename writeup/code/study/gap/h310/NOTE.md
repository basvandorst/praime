# h310 — adversarial attack on Hypothesis K''

Task: try to refute K'' (section 350) before the project builds on it, on the axes that
killed K: the quantifier over M, the range-of-validity axis, adversarial Y/blocks, and
drift of the constant.

Verdict: **(ii) K'' survives every attack mounted here.**  Registered 20:01:44 UTC,
verdict hashed 20:08:02 UTC before the held-out Y.

What is new rather than replicated:
1. The first octave sweep past M = 2000.  R_oct falls from ~1.4 to ~1 once M >~ 2|N|,
   at three scales — the behaviour the diagonal expansion demands.  No octave anywhere
   exceeds 2.
2. The constant 1.4 is a genuine **off-diagonal** excess (+40% over the exact diagonal
   M|N|), not the Rayleigh restatement 350 gives for it.  Mechanism open: not short-range
   in m (353), not divisibility (here), not the grid (here, extending 353).
3. My own refutation hypothesis — coherent summation when k | m, predicting a Y^{1/6}
   power violation — is dead, with every correlation negative and the model low by
   150-380x.  Its registered test (a max over a subset) passed while its mechanism failed:
   the max rewards luck, the group mean discriminates.
4. K'' is structurally robust to pointwise spikes (R_m = 21.17 contributes 0.005 to its
   octave mean) in a way K' is not — an argument for K'' that 350 does not make.
5. Quantifier gap: K''s M_0 is never defined.  Third night running with a quantifier that
   does not carry its conclusion (K over m, K' over epsilon, now M_0).

Files: narrow.py (own machinery, 6/6 published figures exact), oct.py / oct2.py (octave
sweep), detail.py (per-m with narrow-divisor counts), mech.py (coherence correlations),
p78.py (adversarial Y), p8.py (float64 vs float128), heldout.py.
