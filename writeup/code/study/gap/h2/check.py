# Independent check, plain ints + sympy: first 2000 consecutive primes of range A; queries = z-rough integers in (p, p'] ; identity and means.
import sympy, math
lo = 3_000_000_000
ps = []
it = sympy.primerange(lo, lo + 60000)
for p in it:
    ps.append(p)
    if len(ps) == 2001: break
for z in (31, 10007):
    P = list(sympy.primerange(2, z+1))
    def rough(n): return all(n % l for l in P)
    Q = sum(sum(1 for m in range(ps[i]+1, ps[i+1]+1) if rough(m)) for i in range(2000))
    R = sum(1 for m in range(ps[0]+1, ps[2000]+1) if rough(m))
    # locate check: first rough m > p with pi(m) parity flipped == p'  <=> no prime strictly between (true by construction) and p' rough
    ok = all(rough(ps[i+1]) for i in range(2000))
    print("z=%d sum queries=%d rough in span=%d identity=%s mean=%.4f next-prime-is-rough=%s" % (z, Q, R, Q == R, Q/2000, ok))
