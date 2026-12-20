
## 4. Verdicts under the registered rules (REG_x17_1.md)

VERDICTS

## 5. Honest caveats

* Only the x listed as registered were run with the frozen method; the queue (descending x, K = 1024) reached
  DONE_LIST by the 02:22 UTC stop. NOTDONE_LIST were not run (KILLED_NOTE). The 2^24 and 2^26 rows are pre-registration
  validation runs (seed 424242), labelled as such; they are honest draws of the same method but were not covered by
  the registration.
* The comparison old vs new has only OLDN x with an old value (3.8e8 and 4.8e8 had no hl7 run; X16 interpolated
  them). The pooled se of old - new (about 0.0016) is dominated by the old se.
* hl17's error target 0.0008 is not met at K = 1024 (se 0.0011-0.0013 at 3.4e8-5.4e8). The measured same-sample gain is
  2.9-3.3x in se at large x (about 9-10x in run time at fixed se); se 0.0008 at 5.4e8 needs K of about 2500, i.e. about
  65 min on this box.
* The bias tests are design-based: they show the old sampling estimator is unbiased for the HL quantity that hl7's
  row() defines. Row exactness itself was checked independently at 2^16 and 2^26 (to 1e-15 of S^2Y^2 beyond the known
  C4p error). Not checked: rows at x >= 2^27 against the independent code (memory would have competed with the
  production run). Nothing x-dependent is left in that comparison except table length and C4p, whose error was
  computed exactly at every x.
* c values in the table use the raw kappa of the e-files (no zeta-zero denoising), so they differ from X15's denoised
  c; only differences between old and new T4 are what this agent measured. Any c-model comparison using T4_new on
  these known kappa values is post hoc.
* REG_x17_1 item 5 contained a wrong claim about correlated xorshift seeds; withdrawn in CORR_x17_1_20261218.md
  (sha256 caac353c...), method and rules unchanged.

## 6. For the blind racer

`cd /home/bas/tien-experimenten/nacht/x17_exactT4; gcc -O2 -march=native -o hl17 hl17.c -lm;`
`ulimit -v 1300000; nice -n 10 ./hl17 <x> 1024 $((x % 1000003 + 1717)) > out.txt` (needs 2.13 bytes per unit x, so
x up to about 5.4e8; about 22-27 min at 4.3e8-5.4e8 with the other core busy). Use d4cf_est, d4cf_se and the C4p
correction of ana17.py; T4 = (d4cf_est + eps (d4cf_est + sumS2W2)) / D, eps = 0.307494878758893164 / C4p - 1.
For se <= 0.0008 at 5e8 use K = 2560 (K must be a multiple of 256 so that the 8 folds are balanced in each of the 32 strata).
