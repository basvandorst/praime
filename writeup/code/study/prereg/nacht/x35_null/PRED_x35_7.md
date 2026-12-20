# PRED_x35_7 (agent X35): the origin deficit towards the primes (larger z0)
State: cycle 5 running; seen so far ten cases (2^18: z0 = 19 .. 101; 2^20: 31 .. 101) with pinned/mean of
sum (E - L_2310)^2 between 0.806 and 0.882, rank 0 in all; deficit in percent of the sieve's D at 2^18: 0.03, 0.10,
0.36, 0.62, 0.90 (z0 = 19, 31, 47, 61, 101), at 2^20: 0.04, 0.09, 0.17, 0.27, 0.57 (31, 41, 47, 61, 101).
For the primes (z0 = sqrt x, u = 2) HL[sum Q_2310^2] is about 0.21 D at 2^18 (X34's numbers: D(1+T3+T4) = 0.107 D,
HL[sum L^2] = -2.845 W1, W1 = 0.035 D); a constant deficit of 13.5 percent of it would be 2.8 percent of D, twice
the primes' eps = 1.4 percent. So either the fraction shrinks towards u = 2 or the primes' eps is half an origin
effect. Data (q7.sh, same code as cycle 5): x = 2^18: z0 = 151, 211, 307, 509 (u = 2.49, 2.33, 2.18, 2.00; 100
translates); x = 2^20: z0 = 151, 211 (u = 2.76, 2.59; 80 translates). Nothing of it seen.
Known problem, stated in advance: the unthinned pinned sieve has a density mismatch that grows quickly below u = 3
(-4.6e-3 at 2^18/101; about -11 percent at u = 2, the e^gamma/2 factor), and what L_W does not remove of it,
of order delta^2 x^3 var(S - S_W), goes into sum Q_W^2 as an EXCESS. It was invisible up to delta^2 x = 14
(2^20/101: ratio 0.872). For z0 = 307, 509 I expect it to dominate (ratio > 1); no prediction there.
P7: at z0 = 151 and 211, both x: rank 0 and pinned/mean in [0.80, 0.92] at W = 2310 (posthoc7.py). PASS if all
four. My confidence is low (50 percent): the contamination may already win at z0 = 151.
The deficit in percent of D at z0 = 151, 211 is reported; constant fraction predicts about 1.3 and 1.7 at 2^18.
