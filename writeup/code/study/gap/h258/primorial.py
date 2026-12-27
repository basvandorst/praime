"""Idea 34: the primorial prime-free zone. Exact integers only."""
import json
from math import log
from sympy import isprime, prime, primorial

def zone_check(r, kmax=20):
    """All k*P# + j with 2 <= |j| <= p_{r+1}-1 composite?  Also: is k*P# +- 1 prime?"""
    P = int(primorial(r))              # product of the first r primes
    pr1 = int(prime(r + 1))
    fails, pm1_prime = [], []
    for k in range(1, kmax + 1):
        base = k * P
        for j in list(range(2, pr1)) + [-x for x in range(2, pr1)]:
            if isprime(base + j):
                fails.append((k, j))
        for s in (-1, 1):
            if isprime(base + s):
                pm1_prime.append((k, s))
    return P, pr1, fails, pm1_prime

if __name__ == "__main__":
    out = []
    for r in range(2, 9):
        P, pr1, fails, pm1 = zone_check(r)
        row = dict(r=r, p_r=int(prime(r)), p_r1=pr1, primorial=P,
                   log_P=round(log(P), 4), radius=pr1 - 1,
                   ratio_radius_over_logP=round((pr1 - 1) / log(P), 4),
                   failures=len(fails), n_pm1_prime=len(pm1), pm1_examples=pm1[:4])
        out.append(row)
        print("r=%d p_r=%2d p_{r+1}=%2d  P#=%-14d log P#=%7.3f  radius=%2d  ratio=%.3f  "
              "composite-failures=%d  (k*P#+-1 prime in %d of 40 cases)"
              % (r, row["p_r"], pr1, P, row["log_P"], pr1 - 1,
                 row["ratio_radius_over_logP"], len(fails), len(pm1)))
    json.dump(out, open("primorial.json", "w"), indent=1)
    print("total composite-failures:", sum(r["failures"] for r in out))
