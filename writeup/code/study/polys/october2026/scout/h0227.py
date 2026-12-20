import sys, time, gmpy2
from gmpy2 import mpz, mpfr
p1 = int(sys.argv[1]); budget = float(sys.argv[2]); kmax = int(sys.argv[3])
gmpy2.get_context().precision = int(kmax*gmpy2.log2(p1+1)) + 200
P = mpz(1)
for q in range(3, 5000, 2):
    if gmpy2.is_prime(q): P *= q
def children(lo, hi, k):
    a = int(gmpy2.floor(lo**k)); b = int(gmpy2.ceil(hi**k)) - 1
    out = []
    for m in range(a | 1 if a % 2 == 0 else a, b + 1, 2):
        mm = mpz(m)
        if m > 5000 and gmpy2.gcd(mm, P) != 1: continue
        if gmpy2.is_strong_bpsw_prp(mm):
            nlo = max(lo, gmpy2.root(mpfr(m), k)); nhi = min(hi, gmpy2.root(mpfr(m + 1), k))
            if nlo < nhi: out.append((m, nlo, nhi))
    return out
t0 = time.time()
stack = [[(p1, mpfr(p1), mpfr(p1 + 1))]]
path = []
best = []
while stack and time.time() - t0 < budget:
    if not stack[-1]:
        stack.pop(); path.pop() if path else None; continue
    node = stack[-1].pop(0)
    path.append(node)
    if len(path) > len(best):
        best = list(path)
    k = len(path) + 1
    if k > kmax: break
    ch = children(node[1], node[2], k)
    if not ch:
        path.pop(); continue
    stack.append(ch)
print("depth", len(best), "time", time.time() - t0)
lo, hi = best[-1][1], best[-1][2]
E = 1
while mpfr(2)**(-E) * 4 > hi - lo: E += 1
a = int(gmpy2.ceil(lo * mpfr(2)**E)) + 1
open("/tmp/prime/scout/h0227_best_%d.txt" % p1, "w").write("%d %d %d\n" % (len(best), a, E))
