# Agent B (theory) predictions for prime moduli of degree 13-16 (registered 2026-12-16 ~22:06 UTC)

Registered before any degree >= 13 computation and without seeing a_census or c_char3.
Basis: own recomputation of all prime moduli of degree <= 12 (survey3.py, strict test |phi - p/q| < 1e-11,
q <= 1000) plus the structural facts below.

## Structural facts used (proved or checked on degree <= 12)

S1. Per prime P and order m there is exactly ONE Galois orbit of characters (c -> a c, gcd(a, N) = 1, acts
    transitively on characters of order m). With N2 (Galois closure), "fraction of characters of class (e, m) with
    a rational pair" = "fraction of degree-e primes P whose order-m characters have a rational pair".
S2. The rational-pair structure is constant on PGL2(F_2)-orbits of primes (t -> t+1 preserves L(u, chi);
    t -> 1/t preserves the completed L up to a rotation u -> lambda u, which keeps ratios). Training: every
    orbit is all-or-nothing (checked degree 6-12). So counts of primes with pairs are sums of orbit sizes (1,2,3,6).
S3. Non-lift characters carry rational pairs only on the very small symmetric primes Phi_5 (e=4, m=15) and
    Phi_9 (e=6, m=9). None in degree 8, 10, 12 at all, including all m with -1 in <2> mod m
    (17, 11, 33, 13, 65, ...). The large-m lifts with k = e/2 (r = e/k = 2) die out: (10,31) 0/99, (12,63) 0/335,
    and odd degree has none: (9,7) 0/56.
S4. Training frequencies (primes with a pair / all primes):
    m=3: 3/9, 6/30, 9/99, 11/335 (e = 6, 8, 10, 12; the absolute count grows slowly, the fraction falls).
    m=7: (6) 3/9, (9) 0/56, (12) 39/335.  m=15: (8) 6/30, (12) 41/335.  m=5: (8) 0/30, (12) 6/335.
    m=9: (12) 3/335.  m=21: (12) 6/335.  m=31: (10) 0.  m=63: (12) 0.
    Denominators seen on lifts: m=3: {2,3,6}; m=5: {2}; m=7: {2,3,4,14,28}; m=9: {9}; m=15: {2,3,5,6,10,15,30};
    m=21: {7,14}. NOTE: (12,7) has denominator 3 on one orbit of 6 primes, which does NOT divide
    2 m (e/k) = 56: the PREREG calibration sentence behind HD3 is already false on its own training data.

## Predictions per class (fraction = fraction of primes = fraction of characters of that class)

Degree 13 (630 primes; only m = 8191):
* every class: 0 rational pairs. (No lifts, no PGL2(F_2) symmetry possible in odd prime degree.)

Degree 14 (1161 primes):
* (14,3)   (k=2, r=7): fraction point 1.3 %, 90 % interval [0.2 %, 4 %]; denominators in {2, 3, 6}.
* (14,127) (k=7, r=2): 0.
* non-lifts m in {43, 129, 381, 5461, 16383} (43 and 129 have -1 in <2>): 0.

Degree 15 (2182 primes):
* (15,7)   (k=3, r=5): point 0, interval [0, 0.5 %].
* (15,31)  (k=5, r=3): 0.
* non-lifts m in {151, 217, 1057, 4681, 32767}: 0.
* So degree 15 as a whole: point prediction zero rational pairs.

Degree 16 (4080 primes):
* (16,3)   (k=2, r=8): point 0.7 %, interval [0.1 %, 3 %]; denominators in {2, 3, 6}.
* (16,5)   (k=4, r=4): point 0.7 %, interval [0, 3 %]; denominators: 2 (possibly 4).
* (16,15)  (k=4, r=4): point 4 %, interval [1 %, 12 %]; denominators dividing 30, possibly also 4, 12, 20, 60.
* (16,17)  (k=8, r=2): point 0.2 %, interval [0, 1.5 %].
* (16,51), (16,85), (16,255): 0 (at most 0.2 %).
* non-lifts (all m divisible by 257; 257 has -1 in <2>): 0.

In every degree: the primes with pairs form whole PGL2(F_2)-orbits; within a prime all characters of order m
behave alike.

## Predicted verdicts of the registered rules

* HD1: PASS (zero pairs in degree 13).
* HD2: PASS, in the stronger form: no rational pair at all on non-lift characters in degrees 14-16
  (the -1 in <2> escape clause is not needed).
* HD3: probably PASS (about 65 %): the classes expected to have pairs, (14,3), (16,3), (16,15), stay inside
  2 m (e/k) = 42, 48, 120 with denominators in {2,3,6} and divisors of 30. Risk: a (12,7)-type stray denominator
  3 on (16,5) or (16,17) would fail it.
* HD4: FAIL in all three degrees. Lifted characters are dominated by the large-m classes that carry no pairs.
  Predicted share of lifted characters with a pair: degree 14 about 0.02 % (< 0.5 %), degree 15 about 0
  (< 0.1 %), degree 16 about 0.15 % (< 1 %). (Training already gives 2.8 % at degree 12, 0.6 % at degree 10.)
