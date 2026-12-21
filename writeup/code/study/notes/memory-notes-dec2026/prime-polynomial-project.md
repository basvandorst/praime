---
name: prime-polynomial-project
description: "User's prime-generating polynomial record project lives in /tmp/prime (RAM-backed tmpfs); engine psearch2, model, reports, and the 31-run puzzle-1230 result"
metadata:
  node_type: memory
  type: project
  originSessionId: 8f6fb55e-e188-45c6-a39f-b874888d6271
  modified: 2026-10-28T02:44:38.921Z
---

Project (started 2026-10-27): beat prime-generating polynomial records "smarter, not brute force".
All work is in /tmp/prime (README.md, PLAN.md, REPORT.md, RESULT_puzzle1230.md, engine psearch2.c,
runs/ with resumable checkpoints). Note /tmp is a 1.9 GB tmpfs on this machine (RAM-backed) — keep
logs small; 2 cores, 3 GB RAM.

Key facts established: the 57/58 "n of n" records (Dress–Landreau, arXiv:1402.7312) need ~1e6–1e7
core-hours by the best method found; calibrated model in model.py/sizemc.c. Full integer-valued lattice
gains ×16 (d=5) ... ×1e8 (d=8) over integer coefficients (gain.py). Result achieved 2026-10-28:
P(x) = -1280x^2 + 35520x - 185789 gives 31 consecutive distinct primes (|P|) with even period of 1/p
for x=0..30, and the all-positive P(x) = 5x^4 - 330x^3 + 9395x^2 - 130510x + 709337 gives 30 (x=0..29),
beating Prime Puzzles 1230's listed 29 (values ≡ c mod 40 with (10/c) = -1 force even period). Not yet
submitted anywhere (user's call; puzzle page invites email to Carlos Rivera).

**Why:** the user may want to resume runs or submit the result; everything needed is in /tmp/prime.
**How to apply:** check /tmp/prime still exists (tmpfs is cleared on reboot) before referring to files.
