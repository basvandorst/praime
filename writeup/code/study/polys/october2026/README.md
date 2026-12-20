# /tmp/prime — prime-generating polynomial project (night of 2026-10-27/28)

Goal set by user: beat the record for prime-generating polynomials ("n of n":
|P(x)| prime and distinct for n consecutive x). Records: Euler 40, Ruby 45 (d=2),
Dress–Landreau 46 (d=3), 49 (d=4), 57 (d=5), 58 (d=6, 2010). Paper: arXiv:1402.7312.

## Files
- PLAN.md            plan, key findings and corrections, in chronological order
- model.py           heuristic hit-rate model (lattice count × admissibility × size factor)
- gain.py            exact arithmetic gain of denominators p^a / full lattice vs integer coeffs
- model_full.py      model for the full integer-valued lattice (binomial basis), zf.c helper
- model_calib.py     model predictions for the calibration runs (model_calib.txt)
- psearch.c          engine v1 (monomial basis, P=Q/m). Superseded.
- psearch2.c         engine v2: binomial basis, coset enumeration mod 2,3,5,7, exact Cholesky
                     (chol.py), adaptive CRT on b_0, penalty-budget masks, modes run/count.
- night_queue.sh     the overnight run queue (resumable); queue.log; STATUS.md (auto, 15 min)
- runs/<name>/       params.txt log.txt best.txt hits.txt done.txt (checkpoint) chol.txt
- ideas/other_formulas.md  survey of non-polynomial / other record targets (subagent)

## Engine usage
  gcc -O3 -march=native -fopenmp -o psearch2 psearch2.c -lm
  ./psearch2 --N 59 --d 6 --rms 1e7 --Bsup 8e7 --threads 2 --run NAME [--report K]
  ./psearch2 --N 100 --d 5 --mode count --rms 3e7 --Bsup 2.4e8 --P1 97 --budget 16 --target 85 --report 81 --run NAME
  ./psearch2 --check N "bd,...,b0"     # verify a polynomial given in the binomial basis
Polynomials are reported as b=[b_d,...,b_0] meaning P(x)=sum_j b_j*C(x,j) on x=0..N-1.
Convert to ordinary form with sympy/by hand: C(x,j)=x(x-1)...(x-j+1)/j!.
Re-running the same command resumes from runs/NAME/done.txt.
Flags: --mindeg (require b_d != 0, i.e. exact degree); --strictP p (every prime <= p must have no
root on the window; primes in (p, P1] only count against --budget B = max number of window values
divisible by them); --smallfix (keep values equal to +-prime <= P1, needed only for tiny values such
as Euler's 41); --rms R (ellipsoid sum P^2 <= N R^2; set R = Bsup for a pure sup-norm body);
--crt K (max CRT primes). Enumeration prunes every level with the exact bound |Delta^j P| <= 2^j Bsup.
Known limitation: values equal to a sieve prime are treated as composite unless --smallfix.

## Findings so far (details in PLAN.md)
1. Brute force cannot beat 58 here: the model (consistent with DL's results) needs
   ~1e24 raw / ~1e17 effectively-tested candidates for one expected 59-of-59; this
   machine does ~1e15 raw per night. Best possible campaign: ~1e6–1e7 core-hours.
2. Exact arithmetic gain of the full integer-valued lattice vs integer coefficients:
   d=5:16, d=6:~3000, d=7:~2e5, d=8:~1e8 (gain.py). Explains DL's rational records; DL
   already used it for d<=6. Degrees 7–9 are an unexplored region of equal efficiency.
3. Number-field (class-number-one / cyclic Galois) constructions cannot help: the
   families are too thin to compensate (reasoning in PLAN.md).
4. Reachable published records: Dress–Landreau "k of N" table (degree 5: 84/100,
   134/200; degree 6: 83/100) is explicitly non-optimal; quadratic k-of-1000 is
   mis-cited (628 vs Trevorrow's 698/699). Engine rediscovers the known 90/100 quadratic.
