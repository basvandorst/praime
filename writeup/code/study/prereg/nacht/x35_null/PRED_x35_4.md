# PRED_x35_4 (agent X35): is the window at the origin of the pinned sieve short of bilinear energy?
Post hoc observation in the first results of cycle 2 (seen 17:30 - 17:33, x = 2^18 and 2^20; 2^22 not yet seen):
the unthinned pinned sieve (a_l = 0 for l <= z0) has LESS bilinear energy sum_h (E - L_2)^2 than its random
translates when u = ln x/ln z0 is between about 3.6 and 4.2: pinned/mean = 0.833 (rank 0 of 200) at 2^18/z0 = 31
(u = 3.63), 0.900 (rank 0 of 200) at 2^20/47 (u = 3.60), 0.941 (rank 9) at 2^20/31 (u = 4.04), 0.871 (rank 9) at
2^18/19 (u = 4.24); nothing significant for u > 4.7; a large EXCESS (ratio 1.4 to 1.7, linear modes that W = 2 does
not remove) for u <= 3.25. Same sign as the primes' eps. In hybrid A it is diluted to 0.01 - 0.06 percent of D, so the
registered verdict of cycle 2 will not see it; this cycle tests the observation itself on fresh z0.
Data (q4.sh; same code, statistic sum_h (E - L_2)^2, 200 translates at 2^20, 120 at 2^22, pinned sieve run once):
x = 2^20: z0 = 23, 29, 37, 41, 43, 53, 59 (u = 4.42, 4.12, 3.84, 3.73, 3.69, 3.49, 3.40);
x = 2^22: z0 = 37, 61, 71, 83 (u = 4.22, 3.71, 3.58, 3.45), plus the still unseen cycle 2 case 2^22/47 (u = 3.96).
* P4a: in the cases with 3.55 <= u <= 4.15 (2^20: 29, 37, 41, 43; 2^22: 47, 61, 71) the pinned sieve lies in the
  lowest 5 percent of its translates and pinned/mean is in [0.80, 0.97]. PASS if at most one of the seven fails.
* P4b: for u > 4.15 (2^20: 23; 2^22: 37) pinned/mean is in [0.85, 1.05].
* u < 3.55 (2^20: 53, 59; 2^22: 83): transition to the excess; reported, no prediction.
Caveat stated in advance: neighbouring z0 share all but one or two primes, so the cases are not independent; and the
translate distribution is right-skewed, so "below the mean" alone is weak; the rank is the test.
