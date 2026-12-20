# W9b LAWS_1 (registered 2026-12-17, before any test-degree computation)
Literature note from coordinator (Shiomi 2013, Boeckle-Thakur 2017; q=3 non-ordinary example T^3+2T+1) was RECEIVED BEFORE this file.
Setting: q = p^r, P monic irreducible of degree d over F_q, N = q^d - 1, chi_j = omega^{-j} with omega the Teichmueller
character of F_q[t]/P (normalisation verified: Jacobi sums obey Stickelberger, 0 mismatches in 8,757 tests, q=3,4,5).
even <=> (q-1) | j. L* = L/(1-u) (degree d-2) for even j, L (degree d-1) for odd j. Slopes in units v(q) = 1.
Data unit: one character per Frobenius (x p) orbit of j, per P (orbit members share the Newton polygon).
G_q(m): base-p digits m_e (e = 0..rd-1), digit e gives m_e "units" of weight p^(e mod r). G_q(m) = the largest number of
disjoint groups of units each of whose weight sum is a positive multiple of q-1. (q prime: floor(s_p(m)/(p-1));
q = 2: s_2(m); q = 4: A = #units weight 1, B = #weight 2, G = max_t t + floor((A-t)/3) + floor((B-t)/3)).
Hodge polygon HP(j): a = G_q(N-j) - [even] slopes 0, b = G_q(j) - [even] slopes 1, the rest (deg - a - b) slope 1/2.
(q prime: deg - a - b = 0 always, so HP = 0^a 1^b, b = ceil(s_p(j)/(p-1)) - 1.)
Training: q=2 d<=6, q=3 d<=4, q=4 d<=3, q=5 d<=3: HP bound holds 2,754/2,754; NP == HP 2,746/2,754; the 8 exceptions are
all q=3, j = N/2 (quadratic character), NP = (1/2,1/2) instead of (0,1) (P = t^3+2t+1, t^3+2t+2 at d=3; six P at d=4).

TEST SET: q=3 d=5,6 (and 7 if time); q=4 d=4 (and 5 if time); q=5 d=4; q=7 d=3 (and 4 if time). All monic irreducible P.

C1 Sum law: sum of slopes = s_p(j)/(r(p-1)) - 1 (even), (s_p(j) - s_p(j mod (q-1)))/(r(p-1)) (odd; s over r digits),
   for 100% of characters in the test set.
C2 Hodge bound: #slope0 <= a and #slope1 <= b for 100% of test characters.
C3 q=4: every slope lies in {0, 1/2, 1} and NP == HP for 100% of characters (q=4, d=4 and 5 if run).
C4 q prime (3,5,7): every character with j not a multiple of N/(q-1) has NP == HP (100%).
   (i.e. failures of the Hodge polygon occur only for norm characters chi0(Norm), the Kummer curves y^m = P(t), m | q-1.)
C5 q=3: every slope of every character lies in {0, 1/2, 1} (d=5,6).
C6 q=3: at d=5 and at d=6 at least one (P, j) with NP != HP exists (the HP is not always attained).
C7 Exceptions are rare: non-HP (P, orbit) pairs are < 5% of all (P, orbit) pairs in each test (q, d).
C8 Mechanism cross-check (engine): #slope0 equals the largest n with L*_n (resp. L_n) a unit; NP != HP iff the mod-p
   threshold sum S_a(N-j) (sum of x^(N-j) over the monic degree-a polys mod P, partial sums for even) vanishes, or the
   same for j at b. (Checked as consistency, not a discovery.)
Candidates counted: 8 clauses (C1-C8); the law G_q was the only formula tried for q=4 (1 candidate), q prime formula
forced by C1 (1 candidate), exception locus guess (1 candidate: norm characters).
