import random, subprocess, math
from sympy import nextprime, primerange
random.seed(791)
ok = 0; bad = 0; qs = []; gaps = []
for t in range(200):
    p = random.randint(10**12, 10**12 + 10**8)
    out = subprocess.run(["./winpar", "next", str(p)], capture_output=True, text=True).stdout
    # next(p) = q  queries=k ops=...
    q = int(out.split("=")[1].split()[0]); k = int(out.split("queries=")[1].split()[0])
    np_ = int(nextprime(p))
    if q == np_: ok += 1
    else: bad += 1; print("BAD", p, q, np_)
    qs.append(k); gaps.append(np_ - p)
print("ok", ok, "bad", bad, "mean queries", sum(qs)/len(qs), "queries per unit", sum(qs)/sum(gaps))
# window property: between consecutive 31-rough offsets exactly one rough integer; parity = primality of it
small = list(primerange(2, 32))
def rough(n): return all(n % q for q in small)
viol = 0; nwin = 0
from sympy import factorint
for t in range(40):
    p = random.randint(10**6, 10**9)
    prev = p
    for d in range(1, 400):
        if rough(p + d):
            win = range(prev+1, p+d+1)
            roughs = [n for n in win if rough(n)]
            # PP parity with powers of primes <= 31 removed
            pp = sum(1 for n in win if len(factorint(n)) == 1 and min(factorint(n)) > 31)
            from sympy import isprime
            if len(roughs) != 1 or roughs[0] != p+d: viol += 1
            # parity equals primality unless p+d is a proper prime power
            ispp = (len(factorint(p+d)) == 1)
            if (pp % 2) != (1 if ispp else 0): viol += 1
            nwin += 1; prev = p + d
            if isprime(p+d): break
print("windows", nwin, "violations", viol)
