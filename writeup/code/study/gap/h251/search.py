"""h251: the positive direction, implemented.

Group testing with a d-oracle DOES locate a prime factor. This script runs the
algorithm on constructed semiprimes and measures its true resource use: number
of queries AND total query bit-length, against trial division over the same
range. The oracle is simulated from the known factorisation of Y (the algorithm
is only allowed to see oracle ANSWERS, never the factorisation).
"""
import json, random
from sympy import primerange

random.seed(5)

def d_oracle(fY, fs):
    """Exact d(Y*s) from exponent dicts -- stands in for the oracle."""
    f = dict(fY)
    for p, e in fs.items():
        f[p] = f.get(p, 0) + e
    r = 1
    for e in f.values():
        r *= e + 1
    return r

def group_test(fY, S, dY, stats):
    """One query: returns j = |S cap P(Y)| for squarefree Y, via
    d(Y s)/(d(Y) d(s)) = (3/4)^j  with s = prod_{p in S} p."""
    s = 1
    for p in S:
        s *= p
    stats["queries"] += 1
    stats["query_bits"] += s.bit_length()
    ds = 2 ** len(S)
    val = d_oracle(fY, {p: 1 for p in S})
    # solve (3/4)^j = val/(dY*ds) in exact integers: val * 4^j == dY*ds*3^j
    j = 0
    while val * (4 ** j) != dY * ds * (3 ** j):
        j += 1
        if j > len(S):
            raise RuntimeError("no j")
    return j

def find_factor(fY, dY, plist, stats):
    """Binary splitting on plist; returns a prime factor of Y in plist or None."""
    if group_test(fY, plist, dY, stats) == 0:
        return None
    lo, hi = 0, len(plist)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if group_test(fY, plist[lo:mid], dY, stats) > 0:
            hi = mid
        else:
            lo = mid
    return plist[lo]

rows = []
for bound, nsamp in ((10 ** 4, 6), (10 ** 5, 6), (10 ** 6, 4)):
    plist = list(primerange(2, bound))
    big = list(primerange(10 ** 7, 10 ** 7 + 200000))
    for _ in range(nsamp):
        p = random.choice([x for x in plist if x > bound // 10])
        q = random.choice(big)
        fY = {p: 1, q: 1}
        Y = p * q
        dY = 4
        stats = {"queries": 0, "query_bits": 0}
        got = find_factor(fY, dY, plist, stats)
        assert got == p, (got, p)
        # trial division over the same range, counted in bit operations as
        # (one division of a len(Y)-bit number by a len(p)-bit number) per prime
        td_divisions = plist.index(p) + 1
        rows.append({
            "bound": bound, "p": p, "Y_bits": Y.bit_length(),
            "queries": stats["queries"],
            "query_bits": stats["query_bits"],
            "primes_in_list": len(plist),
            "trial_div_divisions": td_divisions,
            "query_bits_per_division": stats["query_bits"] / td_divisions,
        })

out = {"rows": rows}
for b in (10 ** 4, 10 ** 5, 10 ** 6):
    r = [x for x in rows if x["bound"] == b]
    out[f"median_queries_{b}"] = sorted(x["queries"] for x in r)[len(r) // 2]
    out[f"median_query_bits_{b}"] = sorted(x["query_bits"] for x in r)[len(r) // 2]
    out[f"pi_bound_{b}"] = r[0]["primes_in_list"]
print(json.dumps(out, indent=1))
json.dump(out, open("search.json", "w"), indent=1)
