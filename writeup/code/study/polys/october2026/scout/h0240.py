import gmpy2
from gmpy2 import mpz
P = mpz(1); p = mpz(1); hits = []
while p < 400:
    p = gmpy2.next_prime(p); P *= p
    for N in (P - 1, P + 1):
        k = 2
        while True:
            r = gmpy2.iroot(N, k)[0]
            if r <= p: break
            lo = []; q = r + 1
            for _ in range(k):
                q = gmpy2.prev_prime(q) if q > 2 else q
                lo.append(q)
            lo = lo[::-1]
            hi = []; q = r
            for _ in range(k):
                q = gmpy2.next_prime(q); hi.append(q)
            seq = lo + hi
            for i in range(len(seq) - k + 1):
                w = seq[i:i + k]
                if w[0] <= p: continue
                prod = mpz(1)
                for x in w: prod *= x
                if prod == N: hits.append((int(p), int(N - P), [int(x) for x in w]))
            k += 1
print("checked p# +-1 for p<=", p, "hits:", hits)
