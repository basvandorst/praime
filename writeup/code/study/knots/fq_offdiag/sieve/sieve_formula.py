# Exact structure of T(N) = sum_{sqfree g, deg<=D} (N/g), deg N = 2D, N squarefree.
# Generating functions: sum_{monic g} chi(g) u^deg = L(u);  sum_{sqfree} = L(u) (1 - q u^2) / prod_{P|N} (1 - u^{2 deg P}).
# Claim A: S0(m) := sum_{d<=m} a_d - q sum_{d<=m-2} a_d vanishes at m = D for EVERY squarefree N of degree 2D (FE).
# Claim B: T(N) = sum_j c_j S0(D - 2j), where 1/prod(1-u^{2e}) = sum c_j u^{2j}; so T(N) = 0 iff no factor of degree <= D/2 (generically).
import sys, itertools
sys.path.insert(0, '/home/bas/praime/writeup/code/study/fq_quadratic'); from fqvar import jacobi, irreducibles, squarefree_monics, pmul
import numpy as np
q = 3
def monics(d):
    for c in itertools.product(range(q), repeat=d): yield tuple(c) + (1,)
irr = {k: irreducibles(k, q) for k in range(1, 10)}
# determine polynomial convention from fqvar: compare irreducibles(1) to monics(1)
print('irr deg1:', irr[1][:3], 'monic deg1 sample:', list(monics(1))[:3])
def coeffs(N, D):
    a = []
    for d in range(0, 2 * D):
        a.append(sum(jacobi(N, g, q) for g in monics(d)) if d > 0 else 1)  # jacobi(N, 1) returns 0 in fqvar; g = 1 counts 1
    return a
def S0(a, m):
    if m < 0: return 0
    return sum(a[:m + 1]) - q * sum(a[:max(m - 1, 0)])
def T_direct(N, D):
    return 1 + sum(jacobi(N, g, q) for d in range(1, D + 1) for g in squarefree_monics(d, q))
for n, m in [(2,6), (1,5), (3,9), (1,3), (3,3), (3,5)]:
    D = (n + m) // 2; A = irr[n][:4]; B = irr[m][:4]; okA = okB = tot = 0; vals = []
    for f in A:
        for f2 in B:
            if f == f2: continue
            N = pmul(f, f2, q); a = coeffs(N, D); tot += 1
            okA += (S0(a, D) == 0)
            # c_j from 1/((1-u^{2n})(1-u^{2m}))
            c = np.zeros(D + 1, dtype=np.int64)
            for i in range(0, D // (2 * n) + 1):
                for j in range(0, D // (2 * m) + 1):
                    k = 2 * (i * n + j * m)
                    if k <= D: c[k] += 1
            Tf = sum(int(c[k]) * S0(a, D - k) for k in range(0, D + 1, 2))
            Td = T_direct(N, D); okB += (Tf == Td); vals.append(Td)
    print('(%d,%d) D=%d: %d pairs | Claim A S0(D)=0: %d | Claim B formula = direct: %d | T values %s' % (n, m, D, tot, okA, okB, sorted(set(vals))), flush=True)
