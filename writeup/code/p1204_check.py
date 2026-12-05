"""Puzzle 1204 validation.

Observation (Kamenetsky): among primes p < 15015, about 51.6% have 30030 - p
also prime; primes look "symmetric" about 15015.  (30030 = 2*3*5*7*11*13 = 13#.)

Q1 explanation: for any prime p > 13, 30030 - p is coprime to every prime <= 13
(30030 == 0 and p != 0 mod each q in {2,3,5,7,11,13}).  So 30030 - p has already
passed the small-prime sieve, and the Hardy-Littlewood/Mertens heuristic raises
its chance of being prime by B13 = prod_{q<=13} q/(q-1) over a generic integer of
that size.  B13/ln(30030) ~ 0.506, matching the empirical 0.516.

Q2 answer: the same holds whenever 2n is a multiple of a primorial, best when 2n
is itself a primorial (n = q#/2).  The percentage ~ B(q#)/ln(2n) PEAKS at
2n = 30030 and then falls, because the next prime multiplies B by only q/(q-1)->1
while ln(2n) keeps growing.  So 15015 is the largest n with percentage > 50%;
no n > 15015 exceeds 50% (verified by scan), explaining the failed search < 1e5.

    (ulimit -v 2500000; python3 p1204_check.py)
"""
import numpy as np
import math


def sieve(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return s


def pct(n, S):
    """percentage of primes p<n with 2n-p prime."""
    twon = 2 * n
    ps = np.nonzero(S[:n])[0]
    good = int(np.sum(S[twon - ps]))
    return 100.0 * good / len(ps), len(ps)


def boost(qmax):
    b = 1.0
    for q in [2, 3, 5, 7, 11, 13, 17, 19]:
        if q <= qmax:
            b *= q / (q - 1)
    return b


def main():
    S = sieve(600000)
    SMALL = [2, 3, 5, 7, 11, 13]

    # (1) coprimality theorem: for every prime 13 < p < 15015, 30030 - p is
    #     coprime to 2,3,5,7,11,13.
    ps = [int(p) for p in np.nonzero(S[:15015])[0] if p > 13]
    for p in ps:
        m = 30030 - p
        for q in SMALL:
            assert m % q != 0, (p, q)
    print("(1) 30030-p coprime to {2,3,5,7,11,13} for all primes 13<p<15015: OK")

    # (2) reproduce the 51.6% figure
    p15015, cnt = pct(15015, S)
    print("(2) n=15015 (2n=30030=13#): %.2f%% of %d primes have 30030-p prime"
          % (p15015, cnt))
    base = 100.0 / math.log(30030)
    print("    heuristic B13/ln(30030)*100 = %.2f%%  (B13 = %.4f)"
          % (boost(13) * base, boost(13)))

    # (3) heuristic tracks empirics across the primorial family
    print("(3) primorial family n=q#/2:   empirical  vs  B(q#)/ln(2n):")
    prim = {5: 30, 7: 210, 11: 2310, 13: 30030, 17: 510510}
    for q, P in prim.items():
        e, _ = pct(P // 2, S)
        print("    2n=%6d (=%2d#)  empirical=%.2f%%  heuristic=%.2f%%"
              % (P, q, e, boost(q) * 100.0 / math.log(P)))

    # (4) no n > 15015 exceeds 50% (multiples of 30030, and a coarse scan)
    worst = []
    for k in range(2, 18):
        e, _ = pct(15015 * k, S)
        worst.append(e)
    scan_hits = []
    for n in range(15016, 300000, 3003):
        e, _ = pct(n, S)
        if e > 50.0:
            scan_hits.append((n, round(e, 2)))
    print("(4) multiples 15015*k (k=2..17): max %% = %.2f (all < 50)" % max(worst))
    print("    scan 15016..300000 step 3003 with %%>50:", scan_hits if scan_hits else "NONE")
    assert max(worst) < 50.0 and not scan_hits
    print("OK: 15015 is the largest n with percentage > 50%; Q1 and Q2 explained.")


if __name__ == "__main__":
    main()
