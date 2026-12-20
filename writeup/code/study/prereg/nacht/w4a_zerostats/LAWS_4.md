# W4a LAWS_4 (2026-12-17): corrected L8 for m >= D+2 (singular-series average over P)
Post hoc diagnosis of L8(iii) at D = 12 (chi2/dof 2.29 > 2, registered FAIL stands): A1(m) = sum over k (deg k = m-D,
t(t+1) | k) of Lambda(1 + kP), averaged over primes P. Averaging over P (not over k) gives the local factor
|Q|(|Q|-2)/(|Q|-1)^2 for Q not dividing k and |Q|/(|Q|-1) for Q | k, i.e. E Lambda(1+kP) = (|P|/(|P|-1)) 4 C g(k),
g(k) = prod_{Q | k, deg Q >= 2} (|Q|-1)/(|Q|-2), C = 0.832878 (same as the twin singular series). LAWS_3 used 4 instead
of 4 C g(k). Code: l8p.py. Training for L8' = D = 8..12 (D = 11, 12 already inspected): chi2/dof over m in [D+2, 25]
= 3.34, 2.03, 0.95, 1.34, 0.82 for D = 8, 9, 10, 11, 12 (small D poor: few k, few primes).
Registered before test13p.txt and test14p.txt exist (both still computing at registration).
Candidates since LAWS_3: 1 (L8'), registered.

## L8' predictions (E s_m over all nontrivial characters of prime moduli of degree D; m = D, D+1 unchanged from L8)
see laws4_pred.txt:
 D=13: 15:-0.00183 16:+0.00132 17:+0.00002 18:-0.00018 19:+0.00014 20..25: |.| <= 0.00003
 D=14: 16:-0.00129 17:+0.00093 18:+0.00002 19:-0.00013 20:+0.00010 21..25: |.| <= 0.00002
SE(Re s_m) = sqrt(K(m)/2/(chars/2)).
Pass per D in {13, 14}: chi2/dof <= 2 over m in [D+2, 25] and max |z| <= 4.
