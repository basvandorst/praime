# W5a LAWS_3 (registered 2026-12-17; fitted on n <= 240, test range n = 241..1000 not computed)

Predictions: PRED_3.json (sha256 in HASHES_3.txt), made from the L-zeros alone (double precision) plus the periodic
tie partitions read off n = 61..240. Test data: group-ring exact counts n = 241..1000, computed per modulus only after
this file is frozen (eval3.py).

## L3-1 leaders far out (zeros only)
For each modulus and n = 241..1000, classes are ranked by F(n;a) and grouped where consecutive gaps are <= 1e-8
(numerical floor; float noise on exact ties at n <= 240 is <= 1.3e-12, neglected terms are < 2^(-n/6) < 1e-12).
Claim: for every pair of classes in different groups, the class with larger F has strictly more irreducibles.
Zero tolerance. (Checked with the same floor on n = 121..240: 2,760,300 correct, 0 wrong.)

## L3-2 periodic exact ties far out
For the 33 moduli other than t^6, the exact tie partition at n = 241..1000 equals the one at n - kp in [61,240] with
the LAWS_2 periods (verified as periods on n = 61..240). Zero tolerance.

## L3-3 golden pair, complete law (m = t^4+t+1, classes t^2+t vs t^2+t+1)
tie iff (n odd, n != 5 mod 10) or n = 0 mod 20; for n = 10 mod 20 the leader is the leader at degree n/2
(inheritance through the square term, the zero term cancels exactly); otherwise the leader is sign of the zero term
F(n;6) - F(n;7). Post hoc on n <= 240: inheritance 11/11, leading sign 0 failures. Claim: all n = 241..1000.

## Candidates
4 tried (general square-term inheritance rule for all leading non-exact ties FAILED on n = 61..240: 502 bad of 535,
because cube terms of size 2^(n/3) decide most of them; not registered), 3 registered.
