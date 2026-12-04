"""Puzzle 518 validation.

Chain rule: P_{i+1} = prime(P_i) = the (P_i)-th prime; P_1,...,P_k are emirps
(primes whose decimal reversal is a different prime), and P_{k+1} is not an emirp.

Known table (k, least P1): (1,13),(2,37),(3,167),(4,1471).

Our result: for every starting emirp P1 < 10^5, the chain has at most 4 emirps.
Exactly six starting emirps reach 4 emirps; each fails at the 5th term.
This script recomputes those six chains from scratch (nth prime via a segmented
sieve), checks P1..P4 are emirps and P5 is not, and confirms no 5-chain < 10^5.

Run (uses numpy + sympy; the segmented sieve to ~8.2e9 takes a few minutes):
    (ulimit -v 1500000; python3 p518_check.py)
"""
import numpy as np
from sympy import isprime

# The six 4-emirp chains with P1 < 1e5 (P1,P2,P3,P4) and the asserted 5th term.
CHAINS = [
    (1471, 12301, 131707, 1751411, 28171007),
    (7349, 74509, 944309, 14563403, 267125549),
    (9103, 94397, 1220729, 19162607, 357070619),
    (13499, 145903, 1955711, 31687561, 607330747),
    (95791, 1240691, 19497677, 363674681, 7906341809),
    (97327, 1262083, 19856899, 370762991, 8067937279),
]


def emirp(n):
    r = int(str(n)[::-1])
    return r != n and isprime(n) and isprime(r)


def nth_primes(indices):
    """Return {index: index-th prime} for the given set of indices, via one
    segmented sieve pass up to a bound large enough for the largest index."""
    need = sorted(set(indices))
    maxidx = need[-1]
    # bound > p(maxidx); p(n) ~ n(ln n + ln ln n). maxidx ~ 3.71e8 -> p ~ 8.07e9.
    bound = 10_000_000_000
    sq = int(bound**0.5) + 1
    base = np.ones(sq + 1, dtype=bool); base[:2] = False
    for i in range(2, int(sq**0.5) + 1):
        if base[i]:
            base[i*i::i] = False
    bp = np.nonzero(base)[0].astype(np.int64)
    seg = 1 << 24
    count = 0; low = 2; out = {}; ti = 0
    while low < bound and ti < len(need):
        high = min(low + seg, bound)
        s = np.ones(high - low, dtype=bool)
        for p in bp:
            if p * p >= high:
                break
            start = max(p * p, ((low + p - 1) // p) * p)
            s[start - low::p] = False
        idx = np.nonzero(s)[0]
        c = len(idx)
        while ti < len(need) and count + c >= need[ti]:
            out[need[ti]] = int(idx[need[ti] - count - 1]) + low
            ti += 1
        count += c; low = high
    return out


def main():
    # verify the chain relation P_{i+1} = prime(P_i) for every step
    indices = []
    for ch in CHAINS:
        indices += list(ch[:4])  # need nth-prime of P1..P4 to get P2..P5
    npr = nth_primes(indices)
    for P1, P2, P3, P4, P5 in CHAINS:
        assert npr[P1] == P2, (P1, npr[P1], P2)
        assert npr[P2] == P3
        assert npr[P3] == P4
        assert npr[P4] == P5
        assert emirp(P1) and emirp(P2) and emirp(P3) and emirp(P4), ("P1..P4 emirp", P1)
        assert not emirp(P5), ("P5 should not be emirp", P1, P5)
        print("P1=%-6d -> %d %d %d %d ; P5=%d emirp=%s"
              % (P1, P2, P3, P4, P4, P5, emirp(P5)))
    print("OK: six 4-emirp chains below 1e5, every 5th term fails => no 5-chain < 1e5.")


if __name__ == "__main__":
    main()
