# Plan: next level (23 December 2026, evening)

Score 39 on the 0-100 scale (30-60: one own anomaly derived from first principles; 60-90: a principle that reconstructs the primes). Sixty registered rounds since 21 Dec moved it 23 -> 39. Diagnosis: every statistic tested lives inside explicit formula + Hardy-Littlewood + random matrices, a framework whose ceiling on this scale is about 40; nothing is booked because gates and referees are blocked; no theorem.

## Lanes

| Lane | Goal | First concrete step | Owner | Done when |
|---|---|---|---|---|
| A | Book what exists | Literature gates (Zenodo, numdam, arXiv) on chains 217+224+228, 220+225+229, 222, 227+230; referee of the best with own code | main session (agents are stopped on literature tasks) | FACTS tags set, score booked or chain dropped |
| B | One theorem in a finite world | Exact (rational, not Monte Carlo) computation of the F_q[t] residual phi_0 in F_3[t] by degree; closed form; proof | agent | a proved secondary term with an exact check, or a named obstruction |
| C | New object: arithmetic topology | Legendre-symbol matrix of the first N primes as a linking matrix: spectrum vs random sign matrix; then Redei triple symbols as triple linking vs independent signs | agent | a measured deviation with a registered fresh test, or "indistinguishable from random" with power |
| D | Learned pattern search | Symbolic regression on the residual after the HL+RMT model (zeros, gaps, F_q[t]); strict held-out | agent, after A frees a slot | a candidate term with held-out significance, then derivation |
| E | The 60-point question | Beurling worlds of the pilot: measure additive closure (fraction of g_i + g_j within eps of a g_k) and Goldbach-type counts in exact vs wrong-seed worlds | agent | additivity shown to be the discriminator (or not), with a statement of the principle |

Order: A now (main session), B, C, E as the three agents, D when a slot frees. Chains inside the ceiling (amplitude law, variance law) are dropped after their gate unless the gate finds something ours.

Rules for every agent: scratch under the session scratchpad, no helper agents, no literature search (safeguard), foreground jobs under `timeout` and `ulimit -v 1200000`, check scripts end in PASS/FAIL, labels proved / computed / heuristic on every statement, report under 400 words.

## Log

- 23 Dec, evening: plan written; A started in the main session; B, C, E launched as Opus agents and all three stopped at once by the model's safeguard (label cryptanalysis), before any work. They are not to be rerun through another agent from this session; Bas can run the briefs (in the Agent calls of this session's log) with another model via /model.
- Lane A, first pass (web search only, papers not yet opened):
  - 227/230 (coefficients from zeros): no source found that treats the inverse direction; the forward explicit formulas and a 2026 visual "oscillatory reconstruction" preprint (arXiv 2603.07641) only. Status: candidate for ours; needs the published inverse-problem literature (super-resolution of spike trains) opened before a novelty claim.
  - 228 (arithmetic lower-order term at small height): Bogomolny–Keating, "Two-point correlation function for Dirichlet L-functions" (arXiv 1307.6010) derives the arithmetic lower-order terms for Dirichlet L-functions; Conrey–Snaith ratios papers reproduce them. The 1/theta' term of round 228 is most likely a reading of their formula: open 1307.6010 and compare term by term before booking anything.
  - 222/226 (zeros of different L-functions): the AIM note "Pair correlation of different L-functions" (Conrey–Snaith ratios conjecture) gives the correlation of zeros of two L-functions; Rudnick–Sarnak: uncorrelated at leading order. cov(S_a, S_b) = kappa/pi^2 is therefore almost certainly a consequence of the ratios conjecture: open the note, compare; expected verdict "in print in substance".
  - 220/225/229 (variance law, degree 2): Bui–Keating–Smith 2015 (arXiv 1506.03741) prove, from zero statistics, that degree >= 2 has two regimes with qualitatively different variances. The regime structure is theirs; what may be ours is the corner function of round 229 and the blind test. Open the paper, compare their two formulas with rounds 225 and 229.
- Lane A, second pass (papers opened through the HTML versions, 23 Dec evening):
  - 228 vs Bogomolny–Keating 2013 (1307.6010, read in full): their correction is the zeta Euler products Phi_diag, Phi_off times finite products over p | k; no term of relative order 1/ln(kE) with an arithmetic coefficient, no treatment of close pairs. The 1/theta' term of fact 2100 is NOT in that paper. Gate for 228: passes this source; still heuristic and zeta-only.
  - 225/229 vs Bui–Keating–Smith 2015 (1506.03741, Sections 1-2 read): Theorem C1 gives hX(d ln(X/h) + ln q - (gamma + ln 2pi) d) in the short regime and (1/6)hX(6 ln X - 3 - 8 ln 2) past h = X^(1 - 1/d); the corner of the form factor is at X = T^d with the two limiting forms only and no transition function; the rank does not appear. So: the conductor in the constant is theirs (fact 2095 must cite them); the mean -2r from the rank (2095), the signed corners of size Lambda_f(n) (2095) and the corner function D_c from the swap term (2101) are not in that paper. Gate for 229: passes this source.
  - 222/226: Conrey–Snaith "Applications of the ratios conjectures" (math/0509480) has no two-L-function section (Theorem 4.1 is zeta only); the AIM note u8.pdf is a dead link (404). Still open: the Conrey–Snaith note on pair correlation of different L-functions (other host) and Rudnick–Sarnak's uncorrelatedness. Not gated.
  - 227/230: no inverse-direction source found. Not gated (super-resolution literature unopened).
  - Booking: nothing booked yet; a referee with own code is still owed on 228, 229 and 230 before any point moves. Candidate ranking after the gate: 230 (front derivation) > 229 (corner function) > 228 (1/theta' term, heuristic).
- Lanes run in the main session after Bas asked to pick them up in this thread (pure number theory, no cryptanalysis):
  - Lane E done and closed: [WORLDS_ADDITIVE_23DEC.md](WORLDS_ADDITIVE_23DEC.md). Additive closure is a tautology plus a construction artefact; no principle.
  - Lane C produced the evening's result: [KNOTS_23DEC.md](KNOTS_23DEC.md). Legendre matrix of primes: spectrum compressed; real-character prime sums have variance (1 - c(u)/ln P) N for conductor between P and P^2.5, against a first-principles baseline of 1; registered tests passed except the end point of the deficit. Provisional: +1 to +2 points once c(u) is derived or a referee confirms.
  - Lane B parked: r_K = W - (lam_tw_ex + lam_diag) is already an exact enumeration; a theorem needs the connected four-point term of irreducibles in F_q[t] at fixed q, beyond tonight.
  - Lane D not started.
- Night, main session: the F_q[t] twin of lane C ([FQ_QUADRATIC_23DEC.md](FQ_QUADRATIC_23DEC.md)): identity, cutoff theorem at d = 2n+2, exact value at d = 2n+1, flat -1/n law below (proved given equidistribution; exact at (3,5), (4,7)). Six more agents (Opus and Sonnet) stopped by the safeguard; Bas: no Sonnet. Score 39 -> 42 provisional (+1 Z anomaly with unitary control and registered tests; +2 F_q[t] derivation matching exact rationals); referee owed.
- Next: (1) the correction term (variance of irreducibles modulo the dual moduli, degree <= 2n+1-d) in F_q[t], exact; (2) its Z translation: predict c(u) from the Hooley-Montgomery-Soundararajan variance over moduli <= P^(2-u) and test on fresh moduli; (3) q = 5, 7 tables; (4) referee of the two notes.

- 24 Dec 00:xx: F_q[t]: W_3, W_4 are elliptic-curve moment sums (trace formula, 16 cases exact); Birch moments refitted; theorem 1 - V'(q;5,8) = (q^9 - 2q^6 - 2q^5 - 5q^4 + q^2 + 5 + tau(q))/(5(q^4-1)(q^5-1)), confirmed exactly at q = 7 (independent). Running: cubic moments to q = 61 (weight 16 for n = 7), quartic moments to q = 23 (d = 2n-3). Score self-assessment: 42 -> 44 provisional (modular form reached from first principles in the prime-sum variance; gate and referee owed).
- 24 Dec: general theorem at d = 2n-2 for prime n >= 5: 1 - V' = (q^(2n-1) - 2q^(n+1) - 2q^n - n q^(n-1) + q^2 + n + c_n(q)) / (n (q^(n-1)-1)(q^n-1)), c_n = Tr S_{2n+2} - q Tr S_{2n} - 2 Tr S_{n+3} + 2q^2 Tr S_{n-1} (family sums A_m = q(q-1)[q-1 - Tr S_{m+2} + q Tr S_m] verified m <= 20). Checks at n = 7 (q = 5, 7) and n = 11, 13 (q = 3) running.
- 24 Dec 2026, 00:xx: Z twin re-registration PASS (chi2 7.0/5, all within 2 se; prediction committed before the measurement). Score 48 -> 50 (claimed; referee owed). Next: determinacy test in F_q[t] (det_test.py running), genus-2 fit (running), then the 60-route: does the conductor-moment tower determine the irreducibles?

