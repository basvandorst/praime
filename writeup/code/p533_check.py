"""Puzzle 533 validation.

Claim to prove (Firoozbakht): if phi(sigma(n^2)) = n(n+1) then n is prime
(and then sigma(n^2) is prime) -- or find a counterexample.

What this script checks:
  (A) Lemma: for n > 1, sigma(n^2) >= n^2 + n + 1, with equality iff n is prime.
  (B) Reduction: for a PRIME p, phi(sigma(p^2)) = p(p+1)  <=>  p^2 + p + 1 is prime.
      (Because sigma(p^2) = p^2+p+1 and phi(m) = m-1 iff m is prime.)
  (C) Search: no COMPOSITE n with phi(sigma(n^2)) = n(n+1) up to BOUND.
      Every solution found is prime, and satisfies sigma(n^2) = n^2+n+1 prime.

So the implication reduces exactly to: no composite n satisfies the equation.
Confirmed here with no counterexample; for prime n the behaviour is fully
characterised by (B).

    (ulimit -v 2500000; python3 p533_check.py 200000)     # ~a minute
    (ulimit -v 2500000; python3 p533_check.py 1000000)    # the stated bound
"""
import sys
from sympy import factorint, divisor_sigma as sigma, totient as phi, isprime


def main():
    B = int(sys.argv[1]) if len(sys.argv) > 1 else 200000

    # (A) sigma(n^2) >= n^2+n+1, equality iff n prime  (check small n)
    for n in range(2, 2000):
        s = int(sigma(n * n))
        assert s >= n * n + n + 1
        assert (s == n * n + n + 1) == isprime(n), ("lemma A", n)
    print("(A) sigma(n^2) >= n^2+n+1, equality iff n prime: OK for n<2000")

    # (B) reduction for primes p: cond <=> p^2+p+1 prime
    from sympy import primerange
    for p in primerange(2, 50000):
        cond = (int(phi(int(sigma(p * p)))) == p * (p + 1))
        assert cond == isprime(p * p + p + 1), ("reduction B", p)
    print("(B) for prime p: phi(sigma(p^2))=p(p+1) <=> p^2+p+1 prime: OK for p<50000")

    # (C) full search for solutions up to B; flag any composite one
    sols = []
    comps = []
    for n in range(2, B + 1):
        S = int(sigma(n * n))
        if int(phi(S)) == n * (n + 1):
            sols.append(n)
            if not isprime(n):
                comps.append(n)
            else:
                assert S == n * n + n + 1 and isprime(S)
    print("(C) n <= %d: %d solutions, all prime; composite counterexamples: %s"
          % (B, len(sols), comps if comps else "NONE"))
    print("    first solutions:", sols[:20])
    assert not comps, "COMPOSITE COUNTEREXAMPLE FOUND -> puzzle solved differently!"
    print("OK: implication holds up to %d; reduces to 'no composite n works'." % B)


if __name__ == "__main__":
    main()
