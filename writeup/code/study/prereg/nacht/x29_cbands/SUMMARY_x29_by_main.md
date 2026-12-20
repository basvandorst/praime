# X29 summary, written by the main session (2026-12-18)

The X29 agent was stopped by accident at about 10:58 UTC. Its queues kept running. Verdicts 29 and 29_2 were
written by the registered queues (11:19, 11:47). The main session ran the registered, read-only verdict29_3.py and
verdict29_4.py unchanged at 12:38 UTC. RESULTS_x29.md is the agent's unfinished template; this file replaces it.

Registrations (sha256 all OK): THEORY 09:19:44, REG 09:28:20, REG_2 09:37:52, REG_3 09:47:40, REG_4 09:49:37.
First fresh prime data 09:43:52 (2.2e8). REG_3 and REG_4 were suggested by data already seen (development set and
x = 2.2e8) and are tested only on x computed later. Fresh x completed: 2.2e8, 2.8e8, 1.3e8, 1.7e8, 4.6e8, 2.4e8, 1.5e8
(1.9e8 not started: stopping rule).

## Results
* Bands are four equal-W1 bands in theta = h/x: [0, 0.134], [0.134, 0.293], [0.293, 0.5], [0.5, 1].
* Pooled fresh c_corr per band: 3.396 +- 0.158, 3.097 +- 0.133, 2.488 +- 0.104, 1.903 +- 0.089.
  Small-x reference (2^20..2^24): 3.894, 3.378, 2.767, 2.037.
* R1 (flat profile, the F2[t]-style uniform excess): FAIL, chi2 90.3 (limit 11.34). c is far from uniform in h.
* R2 (shape of the drop from small x to fresh x, mean -0.29): UNDECIDED between uniform-type shapes; drops living
  only at large h or only at small h are rejected.
* R3a (band 4 does not decline): PASS, -0.173 +- 0.087, z = -1.97 (borderline).
* R4 (three-lines form c(theta) = alpha + beta g(theta)): R4a alpha = 1.887 +- 0.087 vs 2, PASS; R4b (the decline
  sits in beta), z = +1.47, FAIL (needed 2.58); R4c PASS; R4d PASS (chi2 11.5, 30 dof).
* Total c_corr (K_th scale) at the seven fresh x: 2.699, 2.729, 2.663, 2.744, 2.688, 2.802, 2.660 (mean 2.71).
  At 2^20..2^24: 3.08, 3.04, 3.01, 2.96, 2.98, 2.99, 3.04, 3.03, 2.88 (mean 3.00).

## Reading
c depends strongly on h/x (3.4 at small shifts, 1.9 at large shifts), so one constant per four-tuple is the wrong
picture. The total drops from 3.00 (x about 4e6) to 2.71 (x about 2e8). Where in h the drop sits is not resolved.
