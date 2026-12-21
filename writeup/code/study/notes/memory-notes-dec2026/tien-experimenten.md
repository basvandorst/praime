---
name: tien-experimenten
description: Ten pre-registered prime experiments (2026-12-10) in /home/bas/tien-experimenten: F_q[t] twins/variance, class numbers vs n^2+n+A, Beurling jitter, Chowla, DGK, Sathe-Selberg, Linnik
metadata:
  type: project
---

Ran 2026-12-10 as follow-up to the praime/kwadraatregel work ([[prime-polynomial-project]], [[kwadraatregel-project]]).
Folder /home/bas/tien-experimenten: PREREG.md (predictions fixed before running), RESULTS.md (verdicts), C engines.
Score 6 pass / 4 fail. Highlights: Hardy-Littlewood for twin irreducibles over F2 holds to 0.1% at degree 26-29;
Keating-Rudnick variance q^(h+1)(n-h-2) holds even at q=2; n^2+n+247757 (d=-991027) beats Euler's n^2+n+41 by 24%.
Pitfall caught: singular-series products must use log1p (a fake +3.8% "effect" came from float cancellation).

**Why:** the user may want to extend one of these (they asked for new directions on the prime distribution).
**How to apply:** read RESULTS.md before proposing more experiments; don't re-run what is there.

Follow-up 2026-12-10: Priemgatengalerij (20 prime-gap visuals, canvas, live sieve to 1e7 + C sieve to 1e11) at
https://claude.ai/artifact/P1bSb4zUzp3FJ6jcfQrzA3, sources in /home/bas/priemgaten. Tien experimenten page:
https://claude.ai/artifact/Tk38VuCQVZSKfF259qccy6. User wants these galleries in Dutch, Hoogtepunten style.
Priemen in 3D (10 three.js variants incl. twister): https://claude.ai/artifact/Wi7tpvtP7L8NZJfKqDqZQq, sources /home/bas/priemen3d.

Round 2 (2026-12-11) in /home/bas/tien-experimenten/ronde2: PREREG.md, RESULTS.md, walk.c (sieve to 1e10, 18 s), hl.c.
6 pass / 2 fail / 2 not run (R5, R6 semiprime races dropped after safety-filter stops on semiprime/factoring topics).
Highlights: mod 4 race per decade 0.995-1.0 but cumulative log density only 0.958 at 1e10; last-digit deficit
(0.25-r) ln x = 1.21 -> 1.49; quadruplets HL 0.997; Goldbach r/HL sd 0.0068. Disk /home was 100% full (174 MB free).
