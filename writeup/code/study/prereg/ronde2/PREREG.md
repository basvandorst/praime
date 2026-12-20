# Ten experiments, round 2: pre-registered predictions (written 2026-12-11, before any code ran)

Theme: the open questions behind the "Priemen in 3D" races (#race, #semirace, #vier) plus clusters, gaps and Goldbach.
Each line: what is measured, the prediction, the pass rule. Nothing below is edited after running;
deviations are reported, not removed. X = 1e10 for prime walks, 1e9 for Omega walks.
Lesson from round 1 kept: singular-series products are summed as log1p terms.

R1  Chebyshev race mod 4. delta(X) = (1/ln X) * integral_2^X 1[pi(t;4,3) > pi(t;4,1)] dt/t (logarithmic density).
    Prediction (Rubinstein-Sarnak, delta = 0.9959 under GRH + LI): delta(1e10) in [0.99, 1.00].
    Validation: the intervals where 1 mod 4 leads start at 26861, 616841, 12306137, 951784481 and 6309280697
    (Bays-Hudson), and nowhere else below 1e10.  PASS: both.

R2  Races mod 3 and mod 8. Prediction: pi(x;3,1) > pi(x;3,2) never happens for x <= 1e10 (first time is 608981813029).
    Mod 8: class 1 has strictly the fewest primes of {1,3,5,7} with logarithmic density >= 0.95 on [100, 1e10].
    PASS: both.

R3  Last-digit bias (Lemke Oliver-Soundararajan), base 10, consecutive primes p_n < p_{n+1}, p_n > 5.
    r(x) = share of pairs with p_n <= x and the same last digit.  Predictions:
    (a) r(x) < 0.25 at every decade x = 1e4 .. 1e10;  (b) r(x) increases from decade to decade;
    (c) D(x) = (0.25 - r(x)) * ln x is constant within +-15% over x = 1e7 .. 1e10 (deficit ~ c / ln x).
    PASS: all three.  (I expect (c) to be the shakiest: LO-S has a slower second-order term.)

R4  Same bias for other moduli q in {3, 7, 12}: share of consecutive primes in the same class mod q.
    Prediction: below the independence baseline sum_a f_a^2 (f_a = observed class shares) at every decade 1e5 .. 1e10,
    for all three q.  PASS: all 18 checks.

R5  Last-digit bias for odd semiprimes (Omega = 2, coprime to 10), consecutive within that sequence, x <= 1e9.
    Baseline: sum_a f_a^2 (the marginal shares are NOT uniform here: p^2 ends in 1 or 9).
    Prediction: repeats below baseline at every decade 1e5 .. 1e9, and the relative deficit (baseline - r)/baseline
    at 1e9 is less than half the primes' relative deficit at 1e9 (denser sequence, weaker repulsion).  PASS: both.

R6  Races of Omega = k mod 4 (odd n <= 1e9), k = 1..4. Heuristic: each prime factor leans to 3 mod 4, and n is 3 mod 4
    iff it has an odd number of such factors; p^2 is always 1 mod 4.  Prediction: leader alternates 3, 1, 3, 1 for
    k = 1, 2, 3, 4, and the predicted leader leads with logarithmic density >= 0.90 on [1e4, 1e9] for each k.
    PASS: all four k.

R7  Prime quadruplets (p, p+2, p+6, p+8), count Q(x) for x = 1e8, 1e9, 1e10.
    Prediction (Hardy-Littlewood): Q(x) ~ C4 * integral_2^x dt/ln^4 t, C4 = (27/2) prod_{p>=5} p^3 (p-4)/(p-1)^4 (~4.1512).
    PASS: ratio Q/HL in [0.97, 1.03] at 1e9 and 1e10.

R8  Maximal gaps below 1e10. Predictions: the largest is 354, after 4302407359 (validation, OEIS A002386);
    every record gap has g / ln^2 p in [0.5, 0.85] for p > 1e4 (Cramer scale, far below 1);
    the number of record gaps is within +-20% of 2 ln(1e10) = 46.  PASS: all three.

R9  Jumping champion. Prediction: 6 is the most frequent gap between consecutive primes <= x at every decade
    x = 1e4 .. 1e10, and N(gap 6)/N(gap 2) increases from decade to decade.  PASS: both.

R10 Goldbach counts. r(n) = #{(p, q) ordered, p + q = n}, n even in [5e5, 1e6], every 500th even n (1001 values).
    HL(n) = 2 C2 prod_{p | n, p > 2} (p-1)/(p-2) * integral_2^{n-2} dt / (ln t * ln(n - t)), C2 = 0.6601618...
    Prediction: mean r/HL in [0.97, 1.03] and standard deviation of r/HL < 0.05.  PASS: both.
