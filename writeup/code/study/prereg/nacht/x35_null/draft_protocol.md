## Protocol notes
* Ten PRED files (PRED_x35_1, 2, 3, 4, 5, 5b, 6, 7, 7b, 8), each with a sha256 file that also hashes the frozen analysis
  script, the run script and the C sources, all read-only; every registration time is in the .sha256 file and in
  CYCLES_x35.md. No reruns, no selection of realisations. Scoreboard of registered predictions: cycle 1 UNBIASED
  (rule from the task), P2 pass, hybrid A and B as predicted, cycle 6 as predicted, P5b pass, P8a pass; FAILED:
  P5 (my prediction TYPICAL; the registered alternative held), P7, P7b, P8b, P3a (window missed, direction right),
  P3b (on half of its data); P4 not run. Six of my own forecasts failed; none of them touches the cycle 1 verdict.
* Cycle 3 part B: a bug in my run script (a shell function overwrote z) left the z-cut runs for W = 210, 2310
  unmade; found at 18:10, the two runs at x = 8192 were made by hand, x = 16384 and the cross-term run dropped. The
  verdict file of part B was written from the frozen function, not by the frozen main.
* Not run: the optional extensions of cycle 1 (small z = 31 at 2^18 and 2^22; x = 2^23) and cycle 4 (q4.sh), both
  dropped for time when cycles 5 to 7b were put first. The registered x of cycle 1 stop at 2^22.
* Slips: (1) the realisations of cycle 1 at different x share seeds, hence the residues of the common primes, so the
  registered pooled sd (independence across x) is slightly too small; the corrected sd is given next to it and
  changes no verdict. (2) Tiny-x dry runs of the cycle 3 quantities were seen before PRED_x35_3; it says so.
  (3) Cycle 4 was registered on a statistic (W = 2) that I then recognised as contaminated by linear modes; cycle 5
  repeats it at W = 210, 2310. (4) Interim looks at running queues happened in cycles 2, 5, 7 and 8 and are logged
  with their times; PRED_x35_5b, 7 and 7b were written after such looks and say what had been seen. (5) The rule of
  hybrid A could not have come out otherwise for u >= 4 (see its section). (6) One gate35 crash (array bound),
  unused. (7) Waiting: one loop with `read -t` (90 s), one awk busy-wait (55 s, a second CPU-bound process next to
  my queue), later foreground until-loops with sleep 2 (five, 0.3 to 3.5 minutes each); otherwise background
  waiters. (8) The harness stores the output of background jobs under /tmp; my code wrote nothing there. (9) One
  shell line lost its `cd` (a stray `&`); it only listed files.
* Machine: one queue at a time, nice 10, ulimit -v 700000 (1300000 for hl29z/hl29zl), every run under 12 minutes.
  Overlaps with the running queue: a 48 s gate (bern_gate, tiny x), the 22 s of tiny-x gate runs of cycle 6, a few
  second-long dry runs, and the python analyses. Queues were stopped and re-chained seven times, always by PID
  of my own processes; a running run script was interrupted once (q3.sh in part B, 18:10:44). Monitor tool not used.
  No tool call was denied.
  Nothing written outside x35_null; X29/X34 files only read. `grep` and /usr/bin/time fail under the ulimit (their
  wrapper needs address space); awk and bash `time` used instead.
