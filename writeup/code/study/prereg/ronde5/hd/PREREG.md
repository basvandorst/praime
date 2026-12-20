# Round HD: the lift (Hasse-Davenport type) law for rational zero relations (registered 2026-12-16, before any degree >= 13 computation)

Background: ronde5/n_galois. For a character chi mod d over F2[t], a "rational pair" is two nontrivial zeros of
L(u, chi) whose ratio is a root of unity (test: continued fraction, denominator <= 1000, error < 1e-13 after
root polishing in long double). Training data: all moduli of degree <= 12. Calibration on the prime moduli there:

* every rational pair on a prime modulus P of degree e belongs to a character of order m that is a LIFT
  (m divides 2^k - 1 for a proper divisor k of e; minimal such k), except two families: (e, m) = (4, 15)
  (the golden law, proved exactly) and (6, 9);
* for lifts, every denominator q divides 2 m (e/k);
* not every lift has a rational pair (e.g. (6,7): 72 of 216 characters on all moduli).

## Rules (prime moduli of degree 13, 14, 15, 16)

* **HD1 (degree 13, the sharp one):** 13 is prime, so there are no lifts. Prediction: zero rational pairs over
  all 630 primes and all 8190 nontrivial characters each. One rational pair refutes it, unless the
  character's order m has -1 in <2> mod m (impossible here: 2 has odd order 13 mod 8191), so no escape.
* **HD2 (support):** in degrees 14, 15, 16, rational pairs occur only for lifts, or for characters with
  -1 in <2> mod m (the (6,9) type). A random sample of at least 20,000 other characters per degree has none.
* **HD3 (denominators):** for lifts in degrees 14-16, every denominator divides 2 m (e/k).
* **HD4 (frequency):** in each of degrees 14, 15, 16, at least 10 percent of the lifted characters have a
  rational pair.

Agents: a_census computes (agent A); b_theory derives without seeing a_census output (agent B); c_char3 asks
the same over F3[t] (agent C). Each registers its own predictions before computing.
