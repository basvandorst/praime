# Pilot B: which features of the primes are forced by evenly spaced integers?

Scratch note, 23 Dec 2026. Scripts in this folder; nothing in the repo. Labels: (computed), (heuristic), (memory) = quoted from memory, not checked.

## Set-up
A Beurling system = increasing real generators ("primes"); integers = all products, counted with multiplicity.
$D(x) = N_B(x) - Ax$, $E(x) = \psi_B(x) - x$. Exponents on $[10^3, X]$, $X = 10^6$ (two runs at $10^7$), from the rms in
dyadic windows: $b$ = slope of $\ln \mathrm{rms}\,D$, $\theta_E$ = slope of $\ln \mathrm{rms}\,E$, $\theta_{var}$ = 1/2 + slope of the
rms of $\Delta(x)/\sqrt{\delta x}$, $\Delta = \psi_B((1+\delta)x) - \psi_B(x) - \delta x$, $\delta = 0.1$ (statistic of fact 2050).
Zeros of $\zeta_B$ are found directly in the strip from the integers:
$\zeta_B(s) = \sum_{n \le Y} n^{-s} - N(Y)Y^{-s} + A s Y^{1-s}/(s-1) + s\int_Y^\infty D(x)x^{-s-1}dx$, tail replaced by $\bar D\,Y^{-s}$,
averaged over 12 cut-offs (spread = error). Scan: Re s 0.5..1, Im s 0..30.

**Greedy rule (Eratosthenes read backwards).** Given the primes so far, the next prime is the first $x$ with
$N(x^-) - Ax = -t$. Parameters $(A, t)$ and an optional seed. $(A,t) = (1,1)$ without seed gives the real primes exactly;
$(1/2, 1/2)$ gives the odd primes (computed, both exact to $10^6$). The rule guarantees $D \ge -t$; nothing bounds $D$ above.

## Validation (computed)
- real primes: integers $= 1..10^6$, $b = 0$, $\theta_E = 0.489(22)$, zeros 0.500+14.135i, 21.022i, 25.011i (errors 3e-9).
- greedy $(1,1)$ = real primes, element by element; vectorised greedy = brute-force greedy on four wrong-seed worlds to $10^3$.
- bad system (all primes times 1.1): $\theta_E = 1.01$.
- planted zero (primes deleted/added so that $\psi_B = \psi - 2\mathrm{Re}\,x^{\rho_0}/\rho_0$, $\rho_0 = 0.75+5i$): zero finder returns
  0.751+4.997i, $\theta_E = 0.76$, and that one zero removes 99.6 % of the variance of $E/\sqrt x$.

## Results (X = 1e6; sd of the fit in brackets)
| rule | D rms at 3.6e5 | b (rms) | theta_E | theta_var | zeros of zeta_B found (Re + Im i) |
|---|---|---|---|---|---|
| real primes | 0.5 | 0 | 0.49(2) | 0.49 | 0.500+14.135, 21.022, 25.011 |
| all primes x 1.1 | 2340 | (no A) | 1.01 | 0.94 | |
| planted zero 0.75+5i | 44 | 0.34(2) | 0.76(1) | 0.73 | 0.751+4.997 |
| (i) random shift, a = -1, sigma 0.6 | 13 | 0.30 | 0.49 | 0.49 | |
| (i) a = 0, sigma 0.3 | 23 | 0.33 | 0.49 | 0.49 | |
| (i) a = 0.25 | 25 | 0.32 | 0.48 | 0.48 | |
| (i) a = 0.5 | 64 | 0.42 | 0.47 | 0.47 | none off the line found below 30 |
| (i) a = 0.75, sigma 0.2 | 52 | 0.47(3) | 0.47 | 0.49 | |
| (i) a = 1, sigma 0.05 | 67 | 0.48(2) | 0.59(3) | 0.52 | |
| (ii-a) 25 primes <= 100 moved, rest real | 24 | 0.35 | 0.49 | 0.49 | 0.504+14.140, 0.501+21.020, 0.505+25.007 (errors 5e-3) |
| (ii-b) same 25, rest greedy (A = product) | 9.9 | 0.19(3) | 0.68 | 0.77 | 0.614+14.039, 0.529+20.861, 0.572+24.902, 0.516+28.749 |
| (ii-c) same 25, rest greedy (A = 1) | 8.9 | 0.17(3) | 0.64(6) | 0.72 | |
| (iii) greedy, no seed, t = 0.99 (first prime 1.99) | 6.7 | 0.21(3) | 0.64 | 0.68 | 0.478+13.944, 0.545+20.923, 0.529+24.893 |
| (iii) t = 0.9 (first prime 1.9) | 46 | 0.44(5) | 0.94 | 0.95 | line at 13.4 in the spectrum of E |
| (iii) t = 0.5 (first prime 1.5) | 10.7 | 0.19(1) | 0.90 | 0.91 | 0.919+18.085 (error 1e-5; 99 % of E) |
| (iii) seed 2.1 | 23 | 0.36(1) | 0.89 | 0.90 | 0.907+19.221 (99 % of E), 0.656+28.962 |
| (iii) seed 2.1 with A = 0.9545 | 2960 | 0.96 | 1.0 | 1.0 | (wrong density: D grows linearly) |
| (iii) seed 2, 3.3 | 10.3 | 0.29(2) | 0.78(2) | 0.82 | 0.802+28.929, 0.550+12.650, 0.533+22.009 |
| (iii) seed 2, 3, 5, 7, 11.5 | 3.8 | 0.29(2) | 0.68(2) | 0.69 | 0.666+13.832, 0.686+21.066 |
| (iii) seed = real primes <= 1000 with 997 -> 997.5 | 0.51 (sup 3) | 0.00 | 0.49 | 0.49 | 0.500+14.134, 0.501+21.023, 0.500+25.010 |

At $X = 10^7$ (computed): world $t = 0.5$: the zero stays at 0.9190+18.0849i, $\theta_E = 0.906(3)$; mean of $D$ in windows
2.75 -> 10.27 over $\ln x$ 7.25 -> 15.6 (0.90 per unit of $\ln x$), sup 171. World $t = 0.99$: mean of $D$ 1.52 -> 5.72
(0.50 per unit of $\ln x$), rms 8.65, sup 71; $\theta_E = 0.65$; zeros unchanged to 1e-3.

## What the data say
1. **No law $b \to \theta$.** The measured $b$ lies in 0.17..0.48 for every system with a density, while $\theta$ runs from 0.49
   to 0.94. Pairs: (ii-a) $b = 0.35$, $\theta = 0.49$; greedy $t = 0.5$: $b = 0.19$, $\theta = 0.90$; planted zero: $b = 0.34$, $\theta = 0.76$.
   Flat integers do not force $\theta = 1/2$. (All $b$ here are fits over 3 decades; none separates a power from a power of $\ln x$.)
2. **Greedy flattening moves the zeros off the line.** Same 25 moved primes: with the real primes above them the zeros stay at
   0.50 (this is the trivial factor $\prod (1 - p^{-s})/(1 - p'^{-s})$, cf. fact 2084a); with greedy re-tuning above them $D$ drops
   from 24 to 10 and the zeros go to 0.614+14.04i, 0.572+24.90i. The integers get flatter, the primes get worse.
3. **Greedy alternative worlds are not RH-like.** Every wrong seed gives zeros of $\zeta_B$ inside the strip, unpaired
   (some left, some right of 1/2: there is no functional equation), up to Re 0.92 for defects at the first prime. The earlier
   the defect, the further out: 997.5 -> 0.500; 11.5 -> 0.69; 3.3 -> 0.80; 2.1 -> 0.91; uniform offset 0.01 -> 0.545.
   Confirmed by two independent routes (integers -> $\zeta_B$; primes -> one term $-2\mathrm{Re}\,x^\rho/\rho$ explains 99 % of $E$).
4. **The obstruction, described.** The target lattice $\{(n + t)/A\}$ is closed under multiplication only in the exact worlds
   ($(1,1)$: integers; $(1/2,1/2)$: odd numbers). Elsewhere products fall off the lattice; a deficit is repaired by a prime,
   a surplus can never be removed. So $D + t$ is a walk reflected at 0 with downward drift $A/\ln x$ (the prime density);
   for composite counts with index of dispersion $v$ the stationary height is $v \ln x/2$ (heuristic). Measured: mean $D$
   grows by 0.50 per unit $\ln x$ ($t = 0.99$) and 0.90 ($t = 0.5$). So the best the greedy rule does from a wrong seed is
   $D \asymp \ln x$ on average, not $O(1)$, and the primes carry a feedback (surplus of composites -> fewer primes ->
   later deficit) that shows up as an off-line zero.
5. **A defect late in the seed heals.** 997 -> 997.5 then greedy: $\pi_B = \pi + 1$, sup $D$ = 3, zeros at 0.500.
6. **Failed prediction (ours, heuristic):** for shifts $\sigma p^a$ of the primes above 30 we predicted $b = 1/(4-2a)$
   (independent sawtooth terms for $p < x^{1/(2-a)}$): 0.167, 0.25, 0.333 for $a = -1, 0, 0.5$. Measured (3 draws each, windows
   from $10^4$): 0.35, 0.375, 0.42. The prediction is wrong or far from its asymptotic range.

## Classical versus possibly ours
- Classical (memory): Beurling's PNT criterion; Diamond-Montgomery-Vorhauer (zeros off the line with well-counted integers);
  Grosswald-Schnitzer; moving finitely many primes changes $\zeta$ by a zero-free factor; Hilberdink: the two exponents cannot
  both be below 1/2 (memory, not checked: everything here is consistent with it). Point 1 is the DMV phenomenon on a small scale.
- Possibly ours (no literature search done): the greedy family $(A, t)$ with the real primes as the point $(1,1)$; the measured
  zeros of its worlds (for example 0.9190+18.0849i for $(1, 1/2)$); re-tuning the integers moves zeros off the line; the
  reflected-walk description with mean $D \approx c \ln x$.

## Limits
$X \le 10^7$; exponents are fits, not asymptotics. Zeros only for Im s < 30 (the $t = 0.99$ world has its strongest line of $E$
near ordinate 111, outside the scan). Zero positions assume $D$ stays small beyond the cut-off. One random draw per row in
family (i). Ties (a product exactly on a lattice point, as in the 2.1 world where the primes are integers) are decided with a
tolerance 1e-9: no prime is placed.

## Rerun (from this folder; about 0.1, 2.6, 1.7 min)
```
(ulimit -v 900000; timeout 1200 nice /home/bas/praime/.venv/bin/python3 t_validate.py > validate.log 2>&1)
(ulimit -v 900000; timeout 1200 nice /home/bas/praime/.venv/bin/python3 run_all.py 1e6 > run_all.log 2>&1)
(ulimit -v 900000; timeout 1200 nice /home/bas/praime/.venv/bin/python3 extra.py > extra.log 2>&1)
```
`t_zeros.py` (zero finder on real primes and the planted zero) and `t_greedy1.py` (first look) are optional. `lib.py` holds all functions.
