# PRED_x34_6 (registered while q5.sh is running; none of its output has been opened), agent X34, 2026-12-18

Post hoc finding from the 27 x already analysed (eps34.py): in units of the diagonal term D instead of W1 the
residual is nearly constant: eps = -r W1/D = 1.40 % (2^20 .. 2^24), 1.49 % (2.4e7 .. 4.8e7), 1.26 % (1.3e8 .. 4.6e8),
and 1.39 % at 3e4 .. 4e5 with W = 210. One-parameter description: (true - HL)[sum Q^2] = -eps D, eps = 1.38 %.
Together with cycles 3 and 4 (the class weight is that of D, one power of S) this says the missing term is a
fraction of D, not a multiple of W1.

Replication on the same fresh data as PRED_x34_5 (x = 7e7 and 1e8, c5/, same pipeline, verdict6.py hashed):
P6: mean eps over the two x in [1.18, 1.58] percent. PASS/FAIL by that rule alone. No reruns.
This does not separate "eps constant" from the line of PRED_x34_5 (the line gives 1.28 % here); it only checks
that eps does not leave its band at fresh x. It shares its data with cycle 5, so it is not an independent cycle.
