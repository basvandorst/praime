# X29 supplementary registration 2 (dated 2026-12-18, written before any fresh-x prime data was seen)

Time = mtime of REG_x29_2.sha256. At writing, the only fresh-x files are the theory files hl220000000.txt and
PRED_220000000.json; energy5 at 220000000 is running and its output has not been opened.

Purpose: use the compute left after the registered queue (expected to end about 11:20 UTC) for more fresh x.
Nothing in REG_x29.md changes; its verdict (verdicts29.txt, 5 x) stays the PRIMARY result.

* Extra fresh x, fixed order: 240000000, 150000000, 190000000 (no data of any kind anywhere in the programme tree:
  file names and md/log/sh/py/json/txt contents searched). queue2.sh starts only after "queue end" appears in
  pipeline.log, so there is never more than one heavy process. Same engines, seeds ((x mod 1000003) + 2929), K = 1024,
  same mkpred29.py (PRED written, hashed, read-only before energy5/lin29 of that x).
* Stopping rule: hl29 of an extra x starts only if UTC < 11:40; its data only if UTC < 11:50; anything unfinished at
  12:05 is killed by PID and is "not computed".
* verdict29_2.py = verdict29.py with only the x list (the 5 registered x plus these 3) and the output file
  (verdicts29_2.txt) changed. Its R1/R1b/R2 verdicts over all completed x are SECONDARY (same rules and thresholds).

Hashes in REG_x29_2.sha256 (this file, queue2.sh, verdict29_2.py).
