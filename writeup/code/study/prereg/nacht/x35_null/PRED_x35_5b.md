# PRED_x35_5b (agent X35): the origin deficit of the bilinear energy at W = 2310 is a constant fraction
Seen 17:49 - 17:50 (interim looks at the running cycle 5; posthoc5.py): P5 (TYPICAL) is failing. At W = 210 and 2310
the pinned sieve has LESS bilinear energy than every one of its translates, in all eight cases seen
(2^18: z0 = 19, 31, 47, 61, 101; 2^20: 31, 41, 47), with pinned/mean of sum (E - L_2310)^2 = 0.806, 0.868, 0.838,
0.822, 0.866, 0.882, 0.873, 0.861: a constant fraction, about 15 percent, whatever z0, also where W = 2 shows an
excess. In percent of the sieve's own D the deficit grows with z0 as the bilinear energy does (2^18: 0.03, 0.10,
0.36, 0.62, 0.90 percent for z0 = 19 .. 101).
Not yet seen: 2^20: z0 = 61, 101; 2^22: z0 = 47, 71 (the rest of q5.sh, running).
P5b: in each of these four cases the pinned sieve has rank 0 among its translates in sum (E - L_2310)^2 and
pinned/mean lies in [0.80, 0.90]. PASS if all four; FAIL otherwise. Checked with posthoc5.py as it stands.
