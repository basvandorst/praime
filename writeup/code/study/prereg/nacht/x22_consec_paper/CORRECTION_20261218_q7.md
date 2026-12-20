# Correction (2026-12-18, written by the main session after X24)

X20's characters() in src/los.py builds characters from generators with their RELATIVE orders and treats them as
independent. That is wrong when the group does not split that way: mod 7 (generators 2 then 3, with 3^2 = 2, not 1)
and mod 16 (3 then 5, with 5^2 = 9). Checked by reading the code (main session) and by X24 with explicit characters
and direct sums of the singular series. Moduli 3, 4, 5, 8, 9, 11 are unaffected.

Consequences (X24, x24_consec_theory/RESULTS_x24.md, out/los_constants_fixed.json):
* The LOS first-order constants c2(7; a, b) were off by up to 3.94; c2(16) is numerically unchanged.
* With correct constants, LOS first order has 0/36 wrong-sign cells for q = 7 in all windows 1e13..1e19 (not 8/36).
  The "LOS1 gets the sign wrong" statements for q = 7 were an artefact of our code, not a property of the published
  formula.
* E_LOS1 for q = 7 is about 5x smaller; E_LOS1/E_HLc for q = 7 is 60-80, not 119-400.
* X20 rule R2 stays FAIL as registered (the rule is evaluated as written), but its cause was this bug.
* HLc (the sieve model plus tail) does not use these characters; its verdicts (X20 R4, X21 S2, S5, S7) are unchanged.
  Ratio rules against LOS1 (X20 R5, X21 S3) still pass for q = 7 with the corrected constants (60-80x > 10x).
* All q = 7 LOS1 numbers in PAPER_consec.md must be regenerated from the fixed constants.
