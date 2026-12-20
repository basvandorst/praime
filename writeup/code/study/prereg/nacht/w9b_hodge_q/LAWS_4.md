# W9b LAWS_4 (registered 2026-12-17, BEFORE computing any q=3 d=9 data)
Observed post-hoc (LAWS_3 F3 failure diagnosis + tracecheck.py over all existing data): the registered "first 150 P" for
q=27 d=3 were all trace-zero (coefficient of t^(d-1) = 0); a spread sample (every 40th P, 164 P) gives counts attained and
NP == TP for every (P, orbit) of every P with nonzero trace (158 P x 2193 classes), while each of the 6 trace-zero P misses
in 459 + 12 classes. Across data, "every trace-zero P misses somewhere" holds exactly when d is a power of p and q > 2:
(q,d) = (3,3), (4,4), (8,4), (9,3), (27,3), (5,5) yes; (3,6), (4,6), (3,5), (3,7), (3,8), (7,4), (9,4), (16,3), (4,5) no;
q = 2 (d = 4) never (always ordinary).
H1 q=3, d=9 (d = p^2): every trace-zero irreducible P tested (the first 20 irreducible P in enumeration order, all
   trace-zero) has at least one Frobenius orbit j with counts not attained (#0 < a or #1 < b).
H2 q=3, d=9, spread sample (every 100th irreducible P): every trace-zero P in it misses somewhere (as H1), and at least
   one nonzero-trace P attains the counts for every j.
H3 sum law and Hodge bound 100% on all q=3 d=9 data.
Candidates: 1 (trace-zero & d = p^s); fitted on the 16 (q, d) cases listed.
