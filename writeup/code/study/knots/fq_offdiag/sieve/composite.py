# Is the sum rule a property of primes? Take h monic squarefree COMPOSITE of degree n, f' irreducible of degree n' (coprime), n+n' even:
# T(h,f') = sum_{sqfree g, deg g <= (n+n')/2} (h f'/g). Also h with a square factor.
import sys, itertools
sys.path.insert(0, '/home/bas/praime/writeup/code/study/fq_quadratic'); from fqvar import jacobi, irreducibles, squarefree_monics, pmul
q = 3; n, m = 4, 4; D = (n + m) // 2
gs = [g for d in range(1, D + 1) for g in squarefree_monics(d, q)]
irr = {k: irreducibles(k, q) for k in range(1, 5)}
def T(h, f2): return 1 + sum(jacobi(pmul(h, f2, q), g, q) for g in gs)
# composite squarefree h of degree 4: deg1*deg3, deg2*deg2 distinct, deg1*deg1*deg2 distinct
comp = []
for a in irr[1]:
    for b in irr[3]: comp.append(pmul(a, b, q))
for a, b in itertools.combinations(irr[2], 2): comp.append(pmul(a, b, q))
for a, b in itertools.combinations(irr[1], 2):
    for c in irr[2]: comp.append(pmul(pmul(a, b, q), c, q))
f2s = irr[4][:6]
res = [T(h, f2) for h in comp for f2 in f2s]
print('composite squarefree h (deg 4) x irreducible f\' (deg 4): %d cases, nonzero %d, values %s' % (len(res), sum(1 for r in res if r), sorted(set(res))))
sq = [pmul(pmul(a, a, q), c, q) for a in irr[1] for c in irr[2]]  # a^2 c, degree 4, not squarefree
res2 = [T(h, f2) for h in sq for f2 in f2s]
print('non-squarefree h = a^2 c: %d cases, nonzero %d, values %s' % (len(res2), sum(1 for r in res2 if r), sorted(set(res2))))
