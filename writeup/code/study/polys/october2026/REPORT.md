# Night report — prime-generating polynomials (2026-10-27 → 28)
(auto-updated sections are in STATUS.md; this file is the narrative. Everything lives in /tmp/prime.)

## Bottom line (as of 00:10)
- The 57/58 "n of n" records did not fall tonight, and the calibrated model says they cannot fall
  on a 2-core machine in a night by any method I could devise (details below). The night was spent
  on (a) building and validating a search engine that is the right tool for a real campaign,
  (b) a calibrated cost model, (c) finding and attacking softer published records that ARE in reach,
  (d) a long-shot direct attempt ("lottery") at 59 consecutive primes with degree 5.
- Check STATUS.md / runs/*/hits.txt for any HIT lines; the lottery and k-of-N runs are resumable.

## What was learned (reasoning, not brute force)
1. Dress–Landreau heuristic reproduced and calibrated (model.py, sizemc.c, qtable.py, gain.py):
   expected hits = (lattice points in body) × (small-prime admissibility) × E[∏_x q(|P(x)|)].
   Calibration at N=30 (runs c_d3..c_d6_n30, thousands of 30-of-30 hits): counts agree within 2×.
2. Exact arithmetic gain of the full integer-valued lattice (binomial basis) over integer
   coefficients: ×16 (d=5), ×3000 (d=6), ×2e5 (d=7), ×1e8 (d=8). This is WHY the rational
   records (denominators 4, 72) beat integer ones; DL already used it up to d=6.
3. Number-field constructions (class number one, cyclic Galois groups) cannot generalise Euler's
   41: the families are far too thin to compensate for the arithmetic bonus (PLAN.md).
4. Where hits live: sup-norm bodies ("all 59 values ≤ S") are 10^3–10^5× richer per candidate
   than RMS bodies; within a body, the top 1e-4 of volume holds ~17% of expected hits.
5. Cost truth: one fully sieved candidate (coprime to all p ≤ 61 at all 59 points) costs ~5 ms
   here (≈1.5e5 cheap rejections). A 59-of-59 needs ~1e11–1e13 such candidates depending on
   degree/body → 10^2–10^4 core-years with this engine, ~10× less after optimisation.
   d=5 with all values ≤ 3e5: only ~5e6 candidates and E ≈ 0.04 — but that small region was
   almost certainly inside Dress–Landreau's own degree-5 search box, so it is a long shot
   (running tonight anyway as "lottery_d5_sup3e5", then sup5e5).

## Softer published records attacked tonight (Dress–Landreau Table 2 "k of N", flagged non-optimal)
- degree 5: 84 primes among 100 consecutive values; 134 among 200
- degree 6: 83 among 100
- quadratic k-of-1000: literature cites 628 (Boston–Greenwood) but Trevorrow's x^2+1151x-1023163
  gives 698 (verified here on x=-1..998); the engine reproduces the known 90/100 quadratic.
First attempt with a large body (RMS 3e7) was hopeless (best 71/100 after 4e7 candidates);
relaunched with tight sup bodies (values ≤ 2e6). Results: see STATUS.md and runs/k*/best.txt.

## How to continue
  cd /tmp/prime && ./night_queue3.sh        # resumes every run from its done.txt checkpoint
  python3 bin2poly.py N "bd,...,b0"           # convert a reported b-vector to Q(x)/m and verify
  ./psearch2 --check N "bd,...,b0"             # independent verification
See README.md for engine options; ideas/other_formulas.md for other record targets.

## Result 00:16 — quadratic k-of-1000 (run k1000_d2s)
Exhaustive over all quadratics with |P(x)| ≤ 2e6 for 1000 consecutive x (RMS ≤ 2e6, b_2 ≠ 0),
with no root modulo any prime ≤ 17 and at most 230 window values divisible by primes 19..251:
best = 698 distinct primes = Trevorrow's x^2+1151x−1023163 (rediscovered). Nothing better exists
in that body under those sieve conditions (53 s, 1.5e5 fully tested candidates). Caveat: a hypothetical
700+ polynomial with a root mod 11, 13 or 17 (each costing ≥ 59 values) is excluded by the sieve.

## Note 00:25 — body sizing for k-of-N (lesson)
The admissible lattice forces the leading binomial coefficient b_d into residue classes mod 2,3,5,7:
for quintics b_5 must be a multiple of 30 (leading coefficient 1/4 — exactly Dress–Landreau's shape),
for sextics b_6 a multiple of 10 (1/72). Hence genuine quintics on 200 points need RMS ≳ 1e8; the
k200_d5s attempts with RMS 1e7 and 3e7 were empty. To do later (≈40 min):
  ./psearch2 --threads 2 --run k200_d5x --N 200 --d 5 --mode count --mindeg --Bsup 5e8 --rms 1.5e8 --P1 199 --budget 66 --target 135 --report 126 --limit 30

## 00:55 — why the k-of-1000 (degree 5/6) entries are the softest published records
Dress–Landreau Table 2: degree 5 → 429 primes among 1000 consecutive values; degree 6 → 404 (both
flagged non-optimal). On a 1000-point window the lattice forces |b_5| ≥ 30, so values are ~1e11–1e12
whatever you do; the game is purely arithmetic: a quintic with no root modulo any prime ≤ 251 has
prime probability q ≈ e^γ·ln 251/ln v ≈ 0.36–0.40 per value (qtable_251.txt), i.e. baseline ≈ 380 ± 15.
429 is therefore a ≈3σ event per admissible candidate — a few thousand admissible candidates should
suffice, and the engine produces admissible candidates by construction (CRT + residue masks).
Runs: k1000_d5 (target 430), k1000_d6 (target 405), then k500_d5 (259), k200_d5x (135), then lottery.

## 01:30 — k-of-N conclusion and the switch to Prime Puzzles 1230
k1000_d5 with the finished engine: fully sieved quintics score 296–339 (mean 317, σ≈15) against the
published 429, which is therefore an extreme-value by-product of Dress–Landreau's 1e16-candidate search,
not a soft target; same for the other k-of-N entries. The quadratic entries were exhausted instead:
max 90/100 for |values| ≤ 5e5 and max 698/1000 for |values| ≤ 2e6 (both reproduce the known polynomials).
Now attacking Prime Puzzles 1230 (longest run of consecutive distinct primes P(n) whose reciprocal has an
even decimal period; best listed 29, Rebert, July 2025). Reasoning: if P(x) ≡ c (mod 40) for all x with
(10/c) = −1 (c ∈ {7,11,17,19,21,23,29,33}) then 10 is a quadratic non-residue modulo every prime value,
so ord_p(10) is even automatically. The engine searches P = 40·Q(x)+c directly (new --scale/--shift mode,
sieve adjusted). It rediscovers Rebert's 29-run in 4 s. Sweep: N = 30..36, all 8 classes, degrees 2–4
(puzzle1230.sh → puzzle1230_hits.txt; verify with verify1230.py).

## 02:35 — RECORD-CLASS RESULT (Prime Puzzles 1230): 31 > 29
P(x) = -1280x^2 + 35520x - 185789 gives 31 consecutive distinct primes (absolute value) for x=0..30, all with
even decimal period of 1/p. Verified independently (verify1230.py, psearch2 --check). Details and the
sign-convention caveat in RESULT_puzzle1230.md. Found by reasoning (values ≡ 11 mod 40 force (10/p) = -1)
plus a targeted enumeration, not brute force over all polynomials.

## 05:33 — second record-class result: all-positive 30-run for Prime Puzzles 1230
P(x) = 5x^4 − 330x^3 + 9395x^2 − 130510x + 709337, x = 0..29: 30 consecutive positive distinct primes, each with
even period of 1/p (values ≡ 17 mod 40). Beats the listed 29 under the puzzle's own (positive) convention.
Details in RESULT_puzzle1230.md. Sweep continues for longer runs.

## 06:50 — queue stopped (user: no brute force). Reasoning-only findings from the numbers already in hand
- The all-positive 30-run (values ≡ 17 mod 40) ALSO settles Prime Puzzles 1135 (consecutive primes whose digits do not
  alternate in parity): 17 mod 40 ⇒ 17 mod 20 ⇒ tens digit odd ⇒ the last two digits share parity, so no value can
  alternate. The page's best consecutive run is 23 (the Kazmenko–Trofimov cubic fails at n=22: 70309 alternates);
  Rotondo's own example is 19. Same polynomial, second record, zero search.
- Congruence dictionary for this family of puzzles: even period ⇔ P ≡ 7,11,17,19,21,23,29,33 (mod 40);
  odd period forced by P ≡ 3,27,31,39 (mod 40) (p ≡ 3 mod 4 and (10/p)=+1); non-alternating digits forced by
  P ≡ 11,13,17,19 (mod 20); both at once: P ≡ 11,17,19,33 (mod 40).
- Rebert's 29 (740n²−100n+3943) is itself a one-class polynomial (all values ≡ 23 mod 40); he used the same mechanism.
- Full reptend: the all-positive 30-run has 11 consecutive full-reptend primes at x=0..10 (10 a primitive root);
  no published polynomial record for that property was found.
- Borghi (Zenodo 2026) "monic quartic, 54 consecutive primes" n⁴−106n³+3959n²−60950n+341227 is symmetric about
  n=26.5 (P(n)=P(53−n)); its 54 values are 26 distinct primes. Under the Boston–Greenwood/Dress–Landreau convention
  (distinct) it is a 27-run at best, far below the degree-4 record of 49. His cubic (L=30) also repeats 10303.
- Rowland's 587 question dropped: the reset walk n → n+(lpf(2n−1)−1)/2 reaches 50-digit n within 10^4 steps, so
  it needs full factorisation of each 2n−1, not a 2-core job.
- Puzzle 1135 context from the published n-of-n records (digits checked here): Dress–Landreau quartic
  (3/4x⁴+1/2x³−4323/4x²+34415/2x−62099, x=−16..32) has a 27-long consecutive non-alternating stretch (x=6..32) and 48/49
  non-alternating overall; the quintic 51/57; the sextic 55/58 with longest stretch 24. So under the strict consecutive
  reading the known best is 27 and our all-positive 30-run leads; under the loose "count within the run" reading the
  sextic's 55 leads and the page's 45 was never the best.

## 08:00 — number analysis of the record polynomials (analysis/analyse.py, analyse3.py; outputs alongside)
Polynomials: Euler 40, Legendre 29, Ruby 45, Kazmenko–Trofimov 46, Dress–Landreau 49 (both), 57, 58, Rebert 29, ours 31/30.
Shared, and forced:
- Binomial basis on the window: b_0 odd, every b_j (j≥1) even, in all eleven. Leading b_d = d!·a_d sits in the smallest
  admissible class: 30 (d=5), 10 (d=6), 18 and 54 (d=4). Ruby (72) and KT (−396) are not minimal: for d≤3 the small
  lattice is exhausted and the optimum moves to larger coefficients.
- Galois group is the full S_d for every record of degree ≥3; discriminants carry large unstructured primes. No hidden
  number-field structure except Euler (D=−163) and Ruby: 36x²−810x+2753 = ((12x−135)²−7213)/4, norms of (m+√7213)/2 in
  Q(√7213), 7213 prime, narrow class number 1 (18 reduced forms, one cycle); the step 12 and offset make every value
  avoid 2, 3 and 5.
- Quadratics hit exactly (p+1)/2 residues mod each prime; higher degrees hit fewer residues than a random map
  (DL57 hits 7 of 16 nonzero residues mod 17). Windows sit asymmetrically on the roots (DL58: 4 of 6 roots inside, largest
  value 39,300,979 at the left end).
Chance, after a size-matched unbiased baseline (first baseline used sympy randprime, which samples a prime in proportion
to the gap before it and so never returns the upper twin; that created a fake twin-prime excess):
- decimal/binary/hex reversal primes, palindromes, popcount, digit sum, twins, Sophie Germain, safe primes, 2 or 10 as
  primitive root: all within noise for the published records (largest |z| ≈ 2.5–3.4 over ~100 tests).
Structural only in the one-class puzzle polynomials (Rebert 23 mod 40, ours 11 and 17 mod 40): fixed last digit (3, 9/1, 7),
two possible hex tails, all ≡ 1 mod 4 for class 17 (sums of two squares), 2 never a primitive root when p ≡ ±1 mod 8,
10 a primitive root for ~80% because (10/p) = −1 is forced.

## 09:30 — the real patterns (analysis/bh.py and the residue-row run)
- Zero-free bound (no root mod any prime ≤ z): Euler 37, Ruby 53, KT 43, DL49A 47, DL49B 53, DL57 73, DL58 61, Rebert 31,
  ours 37 and 41. Bateman–Horn constant C(P) = 6.65 … 9.19 and C ≈ e^γ ln z × (1.03 … 1.37): the global prime richness is
  entirely the zero-free bound. C predicts the prime count on 2000 surrounding values within a few percent.
- Runs end on the first root-bearing prime placed one step outside the window (9 of 11): Euler 41|P(−1),P(40); KT 47|P(−1),P(46)
  (47 = n+1); Ruby 59·61 = P(−1); DL49A 53 | P(33); DL49B 101 | P(−36); DL58 103 | P(16); Legendre 59 | P(29);
  ours 41·61·89 = P(−1) and 43 | P(30).
- Residue rows along x are periodic (p; 4p for denominator 4; 9 for DL58 mod 3) and never contain 0. DL49A ≡ 1 (mod 3)
  identically; Ruby ≡ 8 (mod 9) identically, alternating 17/35 (mod 36).
- KT cubic is a pure cube map mod 31 and 37: depressed linear coefficient 2726419 = 31·37·2377, images of size 11 and 13.
  All other images mod p, all records, are random-sized.
- Shared values: 383 (Euler, DL57), 811 (Ruby, KT), 87977 (DL57, ours 30). Chance.

## 10:10 — Prime Puzzles 1209 (lucky / unlucky primes), reasoning-only results
- Lucky sieve to 2.6e6 (numpy) + position test for larger n; validated on Kalogeropoulos' own lucky sextic (11 lucky primes, ok).
- The page's unlucky record, Abs(36n²−810n+2753) "45 distinct unlucky primes", is wrong: the 14 negative values become
  ≡ 1 (mod 6) after Abs and five of them are lucky (A000959): 163, 613, 991, 1693, 1801 at n = 18, 17, 16, 13, 11.
  Only 40 of the 45 are unlucky; the longest consecutive unlucky stretch is 26 (n = 19..44).
- Best consecutive unlucky-prime run inside the published records: 28, Dress–Landreau quartic
  (3/4)x⁴+(1/2)x³−(4323/4)x²+(34415/2)x−62099, x = −16..11 (x = 12 gives 5179, lucky). Other records: Ruby 26,
  ours 23, DL58 18, KT 17, DL49B 15, DL57 14, Euler 14. Longest lucky stretch anywhere: 3 (Ruby), vs the listed 11.
- Forcing: a polynomial with all values ≡ 5 (mod 6) and positive is unlucky throughout; the n-of-n search in that
  class (engine --scale 6 --shift 5) is the direct route to a 30+ unlucky run. Not run (no compute budget).

## Goal "≥ 60 consecutive primes by reasoning, no CPU" — conclusion
Proven ceilings: no polynomial is prime for all n (Goldbach 1752). Class-number constructions: Rabinowitsch/Heegner–Stark
give exactly 40 for x²+x+A (A=41 is the largest), Mollin–Williams real-quadratic analogue ≤ 13 (14 discriminants, Byeon–Stark),
Kim–Hwang cubic criterion gives short runs. Beyond the small-prime sieve, primality cannot be forced by congruences
(values ≡ 1 mod 59# avoid all p ≤ 59 but are ~1e21, far worse than small values), and Chebotarev makes inert-rich families
too thin. So 60 distinct consecutive polynomial primes is a search problem (CAMPAIGN_59.md: ~1e6–1e7 core-hours), not a theorem.
Formulas that do contain ≥ 60 consecutive primes, validated here:
- n² − 79n + 1601, n = 0..79: 80 consecutive prime values, 40 distinct (Euler/Legendre); symmetric about 39.5. Any
  symmetric construction P(x) = S((2x−2c)²) reduces to an n-of-n run of an even polynomial, so beating 80 needs search.
- Fridman–Garbulsky–Glecer–Grime–Tron Florentin (AMM 2019): f₁ = Σ (pₙ−1)/∏_{k<n} p_k ≈ 2.92005097731613…, f_{n+1} =
  ⌊fₙ⌋(fₙ − ⌊fₙ⌋ + 1), ⌊fₙ⌋ = pₙ. With f₁ to 154 digits the recurrence returns 2, 3, …, 281 (60 primes). Encodes the primes.
- Green–Tao (2004): a linear formula a + nd with 60 consecutive primes exists (proven, non-constructive); longest found AP is 27.

## Out-of-the-box answer to "≥ 60 consecutive distinct primes by reasoning": read Euler's formula as the binary form it is
x² + x + 41 is the y = 1 slice of the form F(x,y) = x² + xy + 41y² of discriminant −163 (class number 1, Heegner–Stark).
Theorem (Euler/Rabinowitsch mechanism): a primitive value F(x,y) < 41² = 1681 is prime, because a composite one would have a
prime factor q ≤ 40, every q ≤ 40 is inert in Q(√−163), and an inert prime dividing F(x,y) divides both x and y.
Verified: the distinct primitive values in increasing order are 41, 43, 47, 53, 61, 71, 83, 97, 113, 131, 151, 163, …, 1663, 1669:
126 consecutive values of the formula, all prime and distinct (exactly the 125 primes p < 1681 with (−163/p) = 1, plus 163);
the 127th value is 1681 = 41² at (40, 1). Counting points instead of values: the first 251 primitive points with y > 0,
ordered by value, are all prime. Per row: y = 1..6 give 40, 20, 24, 16, 21, 5 distinct primes.
For consecutive integer inputs the proven ceiling stays 40 (any interleaving of rows, e.g. (t²+163)/4^[t odd], is prime for
t = 0..39 only, since row values grow like t² and must stay below 1681); the searched record stays 58.

## Prime Puzzles 855 (longest composite run of an integer polynomial before its first prime) — beaten by construction
Number analysis: Kamenetsky's 56786730 = ∏{p : p−1 | 60}; Andersen's 7225713885389 + 1 = ∏{p : p−1 | 180} (11 primes), and his
first prime sits at x = 641·L. Mechanism: Fermat, x^n ≡ 1 (mod p) whenever p−1 | n, so x^n + (L−1) is divisible by one covering
prime unless L | x. Degree 360 has 13 covering primes {2,3,5,7,11,13,19,31,37,41,61,73,181}, L = 21626561658972270.
Result: f(x) = x^360 + 21626561658972269 is composite for 1 ≤ x ≤ 21583308535654325459 (= L·998 − 1) and f(L·998) is a
strong probable prime (bases 2,3,5,7 + gmpy2 20 rounds) with 6961 digits. K ≈ 2.16e19, about 4660× Andersen's 4.63e15.
Cost: 299 PRP tests after a 3e6 sieve, ~7 minutes of one niced core. Script p855.py; log p855_n360_k1.log.
Scaling: degree 720 adds 17 and 241 (L ≈ 8.9e19, ~15,800-digit candidates, ~5 h); the first prime is PRP, not ECPP-proven.

## Prime Puzzles 1217 (function of p(n+1), p(n) prime for many successive n) — beaten (scout idea, verified here)
Listed best: Stinchcombe |−45(p(n+1)−p(n))+533|, prime for n = 2..281 (280 values, 12 distinct) and an AP-based 22 distinct.
Mechanism: h = (p(n+1)−p(n))/2 is small for a very long time, so feed it to a record prime-generating polynomial: the value is
prime until the first gap that leaves the polynomial's window. Verified with a sieve to 2.2e7:
- f(n) = |S(h−43)|, S = Dress–Landreau sextic: prime for n = 2..103519 (103,518 successive primes), 53 distinct; first failure at
  p(n) = 1349533 (gap 118). The quintic |Q(h−1)| gives the identical run and count (gap 116 first appears after gap 118).
- f(n) = |h² − 79h + 1601| (Euler, window 80): prime for n = 2..1319944 (1,319,943 successive primes), 41 distinct (gap 180 at
  17051707 gives 2591, prime by luck); first failure at p(n) = 20831323 (gap 210).
## Prime Puzzles 1190 (largest k-digit Friedman prime), k = 10 — closed (scout, verified here)
9999999967 is the largest 10-digit prime and ((9·9+9)/9)^(9+9/9) − 6·7 + 9 = 10^10 − 42 + 9 = 9999999967 uses its digit multiset
exactly once. Listed best was 9993948257 (Vantieghem 2024). Maximum possible, so k = 10 is closed.
## Scout notes (1161–1225): 1204 explained (30030 = 13#, Hardy–Littlewood factor 4.655, 15015 last half-primorial above 50%);
1169: page's "45 distinct" is below the published 46/49/57/58 record polynomials; 1201 and the rest need search.
## Scout notes (1100–1160): no beatable record. 1136 answered by reasoning (d(p−1) or σ(p−1) prime ⇒ p−1 = 2^j ⇒ Fermat prime;
F and G prime together for j = 1,2,4,16; j = 8 gives 9 and 511); 1139 example = |k²−398| with halving, 398 = 20²−2 Richaud–Degert,
monic family scanned to |E| ≤ 4e6: 109 is the max; 1145: every covering prime needs (−6/p) = 1, no covering set cheap enough
to beat Wesolowski's k; 1137: Fortunate numbers nextprime(n#+1)−n# prime for all n ≤ 499 (remark only). Details in scout/.

## Scout 1226–1286 (verified here where marked)
- 1255 (emirps p with sopfr(p + rev p) = p): page lists 17, 107 and a conjecture. Proof: s = p + rev p < 11p and even, so s = kP
  with k ∈ {2,4,6,8,10} and P = s/k prime (plus 54 sporadic even s ≤ 876, VERIFIED); only k = 8 survives the digit analysis,
  giving rev p = 7p − 48, forcing p = 10^n + 7 with P = 10^n + 1 prime, i.e. n = 2^k; 10^(2^k)+1 is prime only for k = 0, 1 among
  known cases (composite for k = 2..23). Complete list {17, 107}; brute force to 2·10^6 agrees (VERIFIED).
- 1267 (emirp counting function): rev p is automatically coprime to 2 and 3 and to 11 (rev p ≡ ±p mod 11), and to 5 iff p's
  leading digit is 1, 3, 7 or 9 (probability 4/9), so P(rev p prime) ≈ (4/9)(2)(3/2)(5/4)(11/10)/ln x = (11/6)/ln x and
  E(x) ≈ (11/6)∫₂ˣ dt/ln² t, limit ratio 11/6 = 1.833 (the page's ratio 1.97 at 10^14 is drifting down towards it).
  VERIFIED counts 36 / 240 / 1646 / 11184 below 10^3..10^6, ratio to the prediction 0.95 at 10^5, 0.98 at 10^6; scout reports
  1.00–1.01 for 10^7..10^14 against the published counts.
- 1269 (lattice triangles with prime sides): u·v = (p²+q²−r²)/2 integral forces an even side, so only {2,2,2} (Z⁴ only) and
  {2,q,q}: Z³ iff q²−1 is a sum of two squares, Z⁴ iff of three, Z⁵ iff q²−1 = 4^a(8b+7) (first q = 31); nothing in Z². Not
  re-verified here beyond the parity argument.
- 1239 Q2: twin-prime product as descending concatenation needs 10^n+1 non-squarefree; all candidates to n = 2000 tested, none;
  bound moves from 400 to 2000 digits (scout run, 9 s).

## Scout 1040–1099 (verified here)
- 1099 (floor-division prime function): listed 120 distinct primes (Vantieghem). The function is block-linear: each block of 10
  is an AP-10 of primes with difference 19# = 9699690 and the floor coefficients are a triangular solve of the block intercepts;
  76 AP-10 starts exist below 6e7, so the record is unbounded. Verified: 57 blocks give 570 distinct primes for n = 0..569
  (H[n] = 35969 + 9699690n − 96801340⌊n/10⌋ − 9796⌊n/20⌋ − …, full list in scout/v1099.py output).
- 1097 (modular, non-polynomial generator): listed 103 primes/42 distinct (Cavegn) and 75/65 (Rotondo). Verified 130 distinct
  primes for n = 0..129: f(n) = 9699690·(n mod 10) + Σ_{j=0}^{12} e_j·((⌊n/10⌋ + j) mod 13) with
  e = [933516151, −104434997, 23700127, −128911085, 56766199, 48442819, −1599797, −152799521, 32343931, −71698241, 45728731,
  44720503, 43956415]/1014.
- 1080 (least y with n solutions of σ₃(x) = y): page has a(2) only. x = 54608832726, 56689652415, 57381413815 all have
  σ₃ = 190592992522906181161863557566464 (VERIFIED; built from the pairs (184926,194315) and (291741,295301) by multiplicativity).
  Scout's full inversion says exactly three preimages, so a(3) ≤ 1.906e32 (inversion not re-run here).
- 1064: proof that every prime factor q of gcd(2^p+1, 3^p+1) is ≡ 1 mod 6p (−3 is a QR since (−3)^p ≡ 1), plus q ≡ 1 or 3 mod 8
  by the parity of (q−1)/2p. 1073: Q1 holds for p < 1.014e20 via maximal-gap tables. 1040: Kalogeropoulos's rule proved for
  N ≡ 2 mod 6 and exact count ⌊(X−2)/6⌋ − π_{5 mod 6}(X−3).

## Scout 920–979 (verified here where marked)
- 969 (semiprimes m = pq with rad(m−1) = rad(φ(m))): listed 8 known, largest 19 digits (Volpatti 2019). Algebraic families make the
  radical identity automatic, leaving only primality of p, q: (1,4): p = (5^k−1)/4, q = 5^k−4 gives m−1 = 5^(k+1)(5^(k−1)−1)/4 and
  φ = 25(5^(k−1)−1)²/4 (same prime set, VERIFIED as an identity); (2,5): p = (7^k−2)/5, q = (7^k−5)/2; (1,2): p = (3^k−1)/2, q = 3^k−2.
  New terms VERIFIED: k=17 (2,5): m = 5411695603795048325536175041 (28 digits); k=21: 31197348228454236739150927323898801
  (35 digits); k=47 (1,4): 66 digits, both factors prime; scout: k=541 (1,2): 516 digits, both PRP ((3^541−1)/2 is a known prime).
- 933 (primes p with p³ ending in p): classification p² ≡ 1 mod 10^L has 8 roots {±1, ±u} + {0, 5·10^(L−1)}; new 160-digit term
  p = 5·10^159 − u_160 = 9078370652478992…574218751, prime, p³ ≡ p mod 10^160 (VERIFIED), missing from the listed family.
- 931 (minimal twin-prime 4×4 magic square): S = 258 proved minimal by exhaustive enumeration of all admissible 8-pair sets with
  S ≤ 257 (scout, 0.14 s; not re-run here). 934: Lava/Schneider conjectures follow from k ≡ 1 mod ord and Weyl equidistribution.

## Scout 980–1039 (verified here where marked) and puzzle 854
- 1028 (prime-generating modular functions Σ(A_i n mod B_i)): listed 41 distinct primes (Kamenetsky 2021). (A n mod (A+1)) = A+1−n
  supplies a constant and terms with B = A·m·L − δ act as floor(n/(mL)), so the 1099 block construction transfers: VERIFIED
  f(n) = (35968n mod 35969)+(9481023n mod 94764426)+(204182n mod 4083624)+(1230n mod 36886)+(13256n mod 530202) is prime and
  distinct for n = 1..49; scout: 14 terms give 129, 21 terms 199. Unbounded under the stated rules.
- 1001 Q4 (anti-divisor sum ratio Q/P): listed 4.7810759738 (van Delden). SAD(P) = σ(2P−1)+σ(2P+1)−4P, Q odd forces 2P−1 = x²,
  and x = M·t with M = 3³5²7²·11·13·…·47 makes σ(x²)/x² large. VERIFIED: P = 391177608521960466267478281835624430526821956454882813
  (54 digits, prime, 2P−1 square, 2P+1 prime), Q = 2159341913041376150843471723268350124352028933652894373 prime, Q/P = 5.5201.
- 1035 (τ(σ(x))·σ(τ(x)) = x): scout proof via Nicolas–Robin and Robin bounds that R(x) < x from 127228 on, sieve to 3e6: roots
  exactly {1, 468, 3240}; closes the puzzle (not re-derived here). 997: exact criterion (m−s+1)² ≤ 4m+1 reconciles the page.
  988: OEIS A308357 now has a(8) = 24, a(9) = 25 (table extension).
- 854 (quadratic with smallest a+b+c, f(0) prime, composite for 1..N with N ≥ 80, then prime): listed 60 (Seiji, 29x²+24x+7, N=89).
  VERIFIED: 28x² + 9x + 11 has f(0) = 11 prime, composite for x = 1..101, f(102) prime; a+b+c = 48. Exhaustive over positive
  coefficients with sum ≤ 60 gives only sums 48 and 60, so 48 is minimal for positive coefficients (b ≤ 0 checked separately).

## Problems & Conjectures scout (93 problems, 115 conjectures; verified here where marked)
- Conjecture 81 (Lava: every prime p has k > 1 with p^k starting and ending with p): PROVED. Tail: p^k ≡ p (mod 10^d) exactly for
  k ≡ 1 (mod ord_{10^d}(p)); head: {k·log10 p} must fall in an interval of length log10(1+1/p) > 0; log10 p is irrational, so Weyl
  equidistribution along that progression gives infinitely many k. The 21 minimal exponents the page marks unknown: 233:138801,
  263:768301, 353:108301, 367:109301, 373:193701, 397:46301, 409:41201, 421:78701, 431:62651, 433:57801, 457:1766101, 461:119701,
  463:56801, 467:174201, 479:53651, 491:33751, 503:91201, 509:104351, 521:282076, 523:59401, 541:438501. VERIFIED exactly here:
  397^46301 (120,327 digits) starts and ends with 397 and no smaller k ≡ 1 (mod 100) passes the head test; 7499:9 and 13:361 reproduced.
- Conjecture 76 (Meisami, six inequalities on p_n^(1/n)): page says they follow from Firoozbakht (conditional). Scout gives
  unconditional proofs from p_k < 2^k, Ishikawa p_{n+m} < p_n p_m and Rosser's bound; VERIFIED numerically for all n, m ≤ 400 (see run).
- Conjecture 80 ("why 25"): structural half proved (reduced numerator is a product of primes ≡ 1 mod 4, so "ends in 25" ⇔ 25 | N);
  the 5-adic drift part verified to n = 1,031,130 but not proved. Conjecture 112 (Rotondo 2026, Lucas–Lehmer-type residues for
  2^(n−1)+3): necessity proved via (2/N), (3/N) and α = 2+√3; sufficiency open. Conjecture 71 (twin-prime product = π): heuristic
  disproof, limit ≈ 3.196 (1.7% above π) from Brun's constant. Conjecture 70: already a theorem (Cohen 1985, consecutive primitive
  roots for all q > 7). Conjecture 2: Chen 1973 covers every even h. Problem 61: Letsko's K = 14, 15, 16 already on the Problem 20 page.

## Retries of dropped puzzles
- 1201 (ceil(1.5n²+bn+c), cousin interprimes at even n, primes at odd n): cracker PROOF that 26 distinct values is optimal. With b = 6j
  the function is G(n+2j), G(k) = ceil(1.5k²+c*), c* ≡ 3 mod 6; mod 5, 7, 11 force c* ≡ 15 mod 2310 and mod 13 leaves no class at
  all, so some value among A−2, A+2, B is a multiple of 13 in every 13 consecutive even or odd n; the only escape is the value 15
  itself (interprime of 13, 17), i.e. c* = 15, which gives exactly the listed family. The listed functions run 51 successive n
  (k = −25..25), also optimal; no other leading coefficient does better. Scans to |c| ≤ 3e7 agree. Nothing to beat; submit the proof.
- 1091 (stairs p + A·n(n+1)): exhaustive for A ≤ 300 and starts p < 2·10^6: longest stairs are A=1: 39 (Euler), A=6: 28 (Cleary's 31),
  A=3: 21 (23), A=2: 17, A=4: 17 (p=653), A=18,138,297: 16. With increments multiples of 6, Cleary's 28 stands in that range.
- 967 Q1 (first n primes split into A, B, C with ΠA − ΠB = ΠC, n > 13): exhaustive over all 3^n assignments in C (int128):
  no solution for 14 ≤ n ≤ 20 (n = 21 see run); n = 13 has exactly 5 solutions (Tramu's and four others), listed in crack/p967 output.
- 957 (largest primes as pandigital ordered expressions): all four types beaten, VERIFIED (digit order, integer evaluation, sprp 3/5,
  30 MR rounds): (a) 1-2+3*(4*5^6)^(7*89), 2989 digits (listed 489); (b) -(1+2)+34^(5*6*7+890), 1685 (listed 753);
  (c) -9+8*7^(6*54*3^2)*1, 2466 (listed 691); (d) -9+8*76^(54-3+2^10), 2023 (listed 691). Probable primes. Method: pick the
  2000–3000 digit window, generate BASE^EXP shapes, sieve, PRP; ~13 CPU minutes.
- 1209 UPGRADE (cracker run, VERIFIED here): P(x) = −3x² + 2799x + 22433, x = 0..33: 34 consecutive distinct positive primes, all
  ≡ 5 (mod 6) hence unlucky by construction (also checked against a full lucky sieve); P(−1) = 19631 and P(34) = 114131 composite.
  Found by the engine in class mode (--scale 6 --shift 5 --positive, N=34, d=4 body, 4 minutes). N=36 not found within 4-minute caps.
  Odd-period companion for 1230 (classes 3, 27, 31, 39 mod 40): no 26-run within the 25-minute budget (near-misses at 25).
- 1145 Q1 (smaller a with k = 3a², covering set for odd n, not Sierpiński): cracker found none; it identified the covering set behind
  the listed a = 153479820268467961: period 360, primes {5,7,11,31,73,97,151,241,631,673,1321,23311} (VERIFIED: every odd n ≤ 1441
  covered, k·2^600+1 PRP so not Sierpiński), and showed the listed a is the exact minimum over that set's 34,560 covers and all sign
  choices; exhaustive over periods dividing 1440 with admissible primes < 1e7 and cyclotomic primes < 1e13: no cheaper set; next
  best a = 2102924150668420411 (same set with 54001 for 23311, VERIFIED). So the listed a is minimal in that natural sense.

## Scouts 800–859 and 860–919 (verified here where marked)
- 808 (palprime palindromic in many bases): listed 82 (1002113112001). p = 108864424468801 is a palindromic prime palindromic in
  227 bases 2..p−2 (VERIFIED with an independent counter that reproduces 82 for the listed prime; even-length representations are
  divisible by b+1 so only odd lengths matter; p−1 = 2^6·3²·5²·7·11·13·37·43·47·101 makes the 3-digit [1,c,1] bases plentiful).
  Runners-up 144968252869441 (135), 129792040297921 (132), 108684262486801 (107).
- 830 (minimal N = Πa_i with Π(a_i+1) = K·N): K = 2012: N = 35757277839360 = 3520·21·4·2^11·3^10 (listed 485664325632000);
  K = 2013: N = 174142586880 = 60·54·2^13·3^8 (listed 386983526400). Identities VERIFIED; minimality per scout's exhaustive DFS,
  which also confirms the listed values for K = 2014..2017.
- 905 (primes from a recursive formula): listed 19 (Cunningham chain). P(x) = x + d + 18·Π_{i=0}^{25}(x − a_i), a_i the PrimeGrid
  AP-27 (a_0 = 224584605939537911, d = 81292139·223092870): f(i) = a_i for i ≤ 26 and f(27) = a_27 + 18·26!·d^26 is a 451-digit PRP:
  28 primes in a row (VERIFIED). Exploits the stated rules (only linear x + d excluded).
- 908 Q2 (descending residues): listed 14. p (65 digits) and q (127 digits) with q = p² − p + 199 give the chain 199, 197, 193, …,
  5, 2, 1: 34 residues, all prime or 1 (VERIFIED by direct recomputation).
- 872 Q1 (consecutive integers of the form p²·Q): 82x² and 83y² consecutive with x, y 76-digit primes, 154 digits (VERIFIED);
  from Q x² − Q' y² = ±1 via Pell convergents, two primality conditions instead of four.
- 890 Q1: 3×3 magic square from three primitive Pythagorean triples is impossible (scout proof via parity/Lucas form and Gröbner
  bases; exhaustive to hypotenuse 2e7 agrees). 806: next extended parasitic terms settled (102564102564 … then 1012658227848).
  816: exact upper-bound table for n = 31..128. 898: minimax selection is a bottleneck assignment problem (polynomial).
## Scout 740–799: 793 beaten for K = 6, 8, 10 (VERIFIED: prime, all digit pairs adjacent, smaller, same length); 790 listed values
proven minimal; 763 counts explained (Fermat family for B); 753 existence proof sketch via Maynard; 752 OEIS has two more terms.
## Scout 560–619: 597 Q2 beaten (9743 vs 9567, VERIFIED, re-centred polynomial); 607 beaten via powers of the record palindromic prime (digit sets VERIFIED for p², p³; primality from Prime Pages).
## Scout 620–679: 677 bipartite parity reduction (VERIFIED balance values); 631 settled by Shiu's theorem (example VERIFIED).
## Scout 680–739: 712 max n = 33 proved; 685 Q3 proved for all N ≥ 14; 725 minimality proved; 720 even-length case closed (scout scripts re-run here: all pass).
## Hunt 500–559: 522 beaten k = 12 → 14 (VERIFIED); 516 Q1 first answer (proof + check, VERIFIED below 1e6 here).
## Hunts 380–499: beats 476 (30), 450 (1290006), 398/438 (1057-digit proven prime); first answers 435, 458, 493, 490. VERIFIED here except 490 (cites Beukers) and the 450 primality (published proof).
## Hunt 200–259: 227 beaten 100 → 239 (VERIFIED, PRP); 249 Q2 smaller pandigital magic sum (VERIFIED, proven).
## Hunt 260–319: 307 beaten (41M-digit Smith number VERIFIED; 17.4G-digit Yates construction by identity), 299 first answer (smallest 9-run). 268 AP27 and 304 rest on published primes.
## Hunt 320–379: beats 324, 340, 356, 359, 342, 373 (first five VERIFIED here; 373 per scout); first answers 325, 353. 356/359 found by annealing.
## Hunt 1–66: 65 beaten degree 3 → 5 (VERIFIED, proven), degree 4 first answer; 60 page errors noted.
## Hunt 67–133: beats 87 Q1 (1041), 87 Q2 (789), 92 n=5, 99 (3001 digits) — 87/99 VERIFIED here; first answers 81c, 106, 92 n=6/7, 87 Q3, 75 Q2.
## Hunt 134–199: 134 Q3 beaten 50 → 201 digits (VERIFIED, PRP); first answers 134 Q4, 170 Q10 (proof), 172 K=9/10, 179 (VERIFIED), 189 threshold 57.
## Pass 2: 639 conditional proof (family VERIFIED to m=3000 here), 720 no solution k ≤ 2400, 434 reduced to almost-perfect problem.
## Pass 2: 1230 odd-period 26-run (VERIFIED); 1209 stays 34 (all quadratics |Q| ≤ 7e4 exhausted at N=36; a logged 35 was in tasks already marked done and could not be recovered).
## Pass 2: 77 R=10 first pine (VERIFIED); 353 n=9 impossible (counts VERIFIED, neighbour bound re-run here: no 14-set with ≤17 neighbours); 333 stays 85.
## Pass 3: 553 beaten 319 → 333 (VERIFIED: sum identity, PRPs, gap composite); 225 657 proven max for A ≤ 4.6e7.
## CORRECTION: 522 k=14 was already on the page (Schneider). Real beat: k = 15 (3355845769 / 5130974053, VERIFIED). 1209 stays 34; symmetric quartic gives 58 consecutive n / 29 distinct, not a beat.

## AUDIT 2026-10-29 (full live pages, cp1252, every page to </html>): withdrawn claims
- 855: page better (Andersen x^1260+…, first PRP at ≈2.30e31; x^540 at 1.49e24). Ours 2.16e19 beats only the proved 4.63e15 case.
- 872 Q1: page better (Wroblewski, p = 10^333 + 6669479355069, n of 1002 digits, re-verified here).
- 933: our 160-digit term is already in van Delden's list (Nov 2018). 969: the k = 541 solution is referenced on the page (A306479).
- 854: ours (N = 101) answers a broader question than the posed "composite on 1..80"; 123 is minimal for that one.
- 1136: already answered (Casini PDF, Vantieghem PNG). 522 k=14 already on page (Schneider); k = 15 stands.
Confirmed BEAT: 38 records. First answers confirmed unanswered: 24 plus rigorous versions of 1255, 685 Q3, 353 n = 9.
## Pass 3 (proof targets): 1096 strict reading (T−σ and T+σ reversals of each other, both prime): no solution for n ≤ 4.47·10^14 via
an exact list of admissible σ values per digit length plus inverse-σ enumeration (n = 46 only satisfies the weaker "both emirps"
reading, which is not the page's 37/73 pattern). 1072 k = 4 reduced to a ≡ 6, 10 (mod 12) with complete congruence proofs; covering
provably cannot finish. 437: proof that no covering system can force all-composite S_p along a progression.
## Pass 4: 1022 new law L2 (VERIFIED n ≤ 20000) + covering obstruction; 672 extended to 4.2e13/1e16; 1072 reduced to a prime triple in 9^b.
## Pass 3: 333 85 proved maximal (B&B over all sums); 72 lower bound 25 → 31 digits, new 8/10 palprime (VERIFIED).
## Pass 4: 419 Q4 beaten P = 31 → 47 (VERIFIED exactly); 1251 Q3 beaten 72 → 477 cycles (all 477 VERIFIED); 413 not cracked.
