# gapH24: the optimal wheel for the x^(1/3) window-parity oracle (loops 325-328)

## Law (derived; telescoping exact for the mean)
Locator (section 36): one window parity per z-rough offset after p; each window holds exactly one z-rough integer, so parity = primality of that integer. Queries per prime = number of z-rough integers in (p, p_next]. Summed over consecutive primes the gaps tile the line, so queries per unit gap = density of z-rough integers = s_z = prod_{l<=z}(1 - 1/l) (exact in the mean over a long run; section 18/39). Buchstab's omega(u)/ln z (u = ln x / ln z) agrees with s_z within 7 % down to u = 3 (buchstab.py). Hence Q(z) = g_mean * s_z ~ u omega(u) ~ e^{-gamma} ln x / ln z.

Cost per prime: Q(z) * c x^(1/3) h_z^(1/6) log x  +  wheel. Mean window length h_z = 1/s_z (6.5 at z=31, 12.3 at z=1000, 16.4 at z=10000), so the oracle factor is h_z^(1/6): 1.11 and 1.17 relative to z=31. Predicted ops ratio: 0.530*1.11 = 0.59 (z=1000), 0.398*1.166 = 0.46 (z=10000).

Wheel cost per prime: pi(z) trial divisions per offset, g offsets: pi(z) g ~ z g / ln z. At z = 10^4 that is 1229 * 37 = 4.5e4 per prime at 1e14, against 3.2e7 oracle ops: negligible. It equals the oracle only at z ~ x^(1/3): there the method has degenerated.

## Degeneration (honest)
A z-rough integer near x is prime with probability 1/Q(z) = 1/(u omega(u)): 0.23 at z=31 (u=8), 0.43 at z=1000 (u=4), 0.58 at z=10^4 (u=3), 1 at z = sqrt x (u=2, s_z-rough = prime: the wheel is a primality sieve). The wheel must stay at z = x^epsilon or (ln x)^k in spirit; the fraction of primes among the candidates is the quantitative measure of how much sieving the wheel does.

## Measured (run_1e12.txt, run_1e14.txt): see REPORT.md. Registration PREDICTION.txt (sha 39ed59f3..., 11:47:39 UTC, before the runs): P1-P5 all pass.
