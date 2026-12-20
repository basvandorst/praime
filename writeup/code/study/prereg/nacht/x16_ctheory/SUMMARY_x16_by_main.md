# X16 summary (written by the main session from the agent's final message; the harness blocked the agent's FINDINGS.md)

Verified by main 23:45 UTC: RULES_x16.md and PRED16.json sha256 OK; RULES 22:31:59, PRED16 22:44:33; data 22:55:44,
23:13:48, 23:43:16 (all after). Theory values at the new x come from a registered smooth fit (degree 3 in 1/log x) over
17 hl7 files, not from direct hl7 runs at 3.8e8 and 4.8e8 (stated in RULES).

* Derived, no fitted constant: c_th = (8/3) b + 2 sum 1/|rho|^2 = 3.2201 + 0.0924 = 3.3125, with b = (gamma + log 2 pi)/2
  the Montgomery-Soundararajan point mass and pairwise additivity of the returned mass (epsilon_k = C(k,2) epsilon).
  Rigorous: sum rule, MS constant, variance algebra, cancellation of all 1-point effects. Heuristic: the uniform
  relative return of the missing mass, random-phase zeros.
* Known-data checks: the h-profile follows S^2 w^2 (not S^2 w); per-bin coefficient 9.65-10.05 vs derived 9.66 at
  2^12..2^18. But the 7 largest known x already put c_th 4.2 sigma high; registered unmodified with that tension stated.
* Blind (3e8, 3.8e8, 4.8e8): c = 2.415, 2.597, 2.577 (+- 0.35). M_th chi2 14.79 > 11.34: REJECTED, verdict FAIL.
  M_const 5.47 and M_emp (2.748) 1.33 both beat M_th; M_ab (X5 frozen) 0.31 fits best.
* Joint 23 x (no weight): M_ab 7.7, M_emp 20.8, M_const 21.3, M_th 58.5. Weighted c over 23 x 2.869 +- 0.069.
* Open: measured/derived falls from about 1.0 (x <= 2^20) to 0.9 (2^22-2^25) to 0.78 (3e8-5.4e8). Either only a slowly
  shrinking part of the missing mass returns pairwise at finite x, or a T4 bias of about 0.6 percent at large x.
