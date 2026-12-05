"""Puzzle 543 validation.

Page examples (primes that are a sum of >=2 consecutive primes to two powers):
    83  = 11+13+17+19+23        = 3^2+5^2+7^2
    503 = 163+167+173           = 2^3+3^3+5^3+7^3

Q1 asks the smallest prime that is simultaneously a sum of >=2 consecutive
primes^2 and a sum of >=2 consecutive primes^3; Q2 adds a power-1 run.

Our (partial) result: enumerating every number that is BOTH a consecutive
prime-square sum and a consecutive prime-cube sum, up to 10^12, gives exactly
ONE value, 23939 = 23^2+...+67^2 = 17^3+19^3+23^3, and it is composite (37*647).
Hence no prime answers Q1 below 10^12, and none below 10^12 can answer Q2 either.

This script recomputes the square-sum set S2 and cube-sum set S3 up to BOUND two
independent ways -- a simple O(pairs) double loop and a numpy prefix-sum sweep --
checks the two agree, verifies the page's 83 and 503, and reports the full
intersection and whether any member is prime.

    (ulimit -v 3400000; python3 p543_check.py 1000000000)      # ~seconds
    (ulimit -v 3400000; python3 p543_check.py 1000000000000)   # the 10^12 claim
"""
import sys
import numpy as np
from sympy import isprime, factorint, primerange


def primes_upto(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0].astype(np.int64)


def sums_simple(power, B, maxp):
    """Set of sums of >=2 consecutive primes^power <= B (plain double loop)."""
    pr = [int(p) for p in primerange(2, maxp + 1)]
    out = set()
    for i in range(len(pr)):
        s = pr[i] ** power
        if s > B:
            break
        for j in range(i + 1, len(pr)):
            s += pr[j] ** power
            if s > B:
                break
            out.add(s)
    return out


def sums_prefix(power, B):
    """Same set via a numpy prefix-sum sweep (independent implementation)."""
    maxp = int(round(B ** (1.0 / power))) + 3
    vals = primes_upto(maxp).astype(np.int64) ** power
    P = np.zeros(len(vals) + 1, dtype=np.int64)
    np.cumsum(vals, out=P[1:])
    chunks = []
    for i in range(len(vals) - 1):
        m = int(np.searchsorted(P, P[i] + B, side='right'))  # first index > limit
        if m - 1 >= i + 2:
            chunks.append(P[i + 2:m] - P[i])
    if not chunks:
        return set()
    return set(int(x) for x in np.unique(np.concatenate(chunks)))


def main():
    B = int(sys.argv[1]) if len(sys.argv) > 1 else 10 ** 9

    # page examples
    assert 11 + 13 + 17 + 19 + 23 == 83 and 3**2 + 5**2 + 7**2 == 83
    assert 163 + 167 + 173 == 503 and 2**3 + 3**3 + 5**3 + 7**3 == 503
    assert isprime(83) and isprime(503)
    print("page examples 83, 503 verified")

    # cross-check the two implementations on a small bound
    small = min(B, 10 ** 9)
    s2a = sums_simple(2, small, int(small ** 0.5) + 2)
    s2b = sums_prefix(2, small)
    s3a = sums_simple(3, small, int(round(small ** (1 / 3))) + 3)
    s3b = sums_prefix(3, small)
    assert s2a == s2b, "square-sum methods disagree"
    assert s3a == s3b, "cube-sum methods disagree"
    print("two implementations agree for S2 and S3 up to %d" % small)

    # the headline enumeration up to B (prefix method; linear memory in |S|)
    S2 = sums_prefix(2, B)
    S3 = sums_prefix(3, B)
    inter = sorted(S2 & S3)
    print("B = %d" % B)
    print("|S2| = %d  |S3| = %d  |S2 n S3| = %d" % (len(S2), len(S3), len(inter)))
    print("intersection:", inter)
    for v in inter:
        print("  %d = %s  prime=%s" % (v, dict(factorint(v)), isprime(v)))
    primes = [v for v in inter if isprime(v)]
    print("prime members of the intersection up to %d:" % B, primes)
    if not primes:
        print("=> no prime answers Q1 below %d (Q2 impossible below it too)." % B)


if __name__ == "__main__":
    main()
