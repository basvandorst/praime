"""Near-divisor counts N(p,h) = #{a in (p^0.41, sqrt(p+h)] : (p mod a) + h >= a} for 20 consecutive primes near each x0, vs h ln(A/z)."""
import sys, json
from math import isqrt, log
import numpy as np, gmpy2
for x0 in [int(float(s)) for s in sys.argv[1].split(",")]:
    p = int(gmpy2.next_prime(x0)); res = {20: [], 100: []}
    for _ in range(20):
        A = isqrt(p + 100); z = int(round(p ** 0.41)); a = np.arange(z + 1, A + 1, dtype=np.int64); m = p % a
        for h in (20, 100): res[h].append(int(((m + h) >= a).sum()))
        p = int(gmpy2.next_prime(p))
    p0 = int(gmpy2.next_prime(x0)); A = isqrt(p0); z = int(round(p0 ** 0.41)); L = log(A / z)
    print(json.dumps(dict(x0=x0, lnAz=round(L, 4), first_p_counts={h: res[h][0] for h in res},
                          mean20={h: round(float(np.mean(res[h])), 2) for h in res}, sd20={h: round(float(np.std(res[h])), 2) for h in res},
                          expected={h: round(h * L, 2) for h in res})))
