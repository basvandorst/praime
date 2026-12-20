# W4a LAWS_5 (2026-12-17): two small extrapolations, registered before test13p.txt, test14p.txt, test13c.txt exist
Deviations from earlier registrations (forced by CPU contention, load ~5 on 2 cores): the degree-14 prime test of LAWS_3
uses every 12th prime of degree 14 (zsp3 14 14 test14p.txt 1 12), not every 3rd; composites of degree 13 for L7 will be
a sample of every 4th composite modulus in enumeration order (zsp3 13 13 test13c.txt 2 4), predictions recomputed by
hlc.py over exactly that sample (299 moduli).
Candidates since LAWS_4: 2 (L10, L11), registered.

## L10 (composite super-repulsion keeps decaying)
R(N) = F_composite(b)/F_prime(b), b = round(0.3/N/0.005) (= 5 at N = 11). Values N = 6..10: 0.453, 0.612, 0.729, 0.803,
0.842; 1 - R shrinks by factors 0.71, 0.69, 0.74, 0.80. Prediction: R(11) in [0.85, 0.90] (composite sample of D = 13
against all primes of D = 13).

## L11 (sign of the L2 residual at m = 18, 19)
At D = 11 and 12 the residual K_meas - K_HL is negative at m = 18 (-0.030, -0.028) and positive at m = 19 (+0.035, +0.032).
Prediction for D = 13 and D = 14 (prime moduli): negative at m = 18, positive at m = 19 (4 signs; chance 1/16).
