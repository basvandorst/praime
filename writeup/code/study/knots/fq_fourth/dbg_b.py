import sys, itertools
sys.path.insert(0, '/home/bas/praime/writeup/code/study/fq_quadratic'); from fqvar import jacobi, irreducibles, squarefree_monics
q, n = 3, 3; irr = irreducibles(n, q)
def polymul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): r[i + j] = (r[i + j] + x * y) % q
    return r
def monics(d):
    for tail in itertools.product(range(q), repeat=d): yield list(tail) + [1]
tup = list(itertools.combinations(irr, 4))[0]; h = tup[0]
for f in tup[1:]: h = polymul(h, f)
c = [sum(jacobi(h, g, q) for g in monics(j)) for j in range(0, 8)]
Z = [1] + [sum(jacobi(h, g, q) for g in squarefree_monics(d, q)) for d in range(1, 8)]
print('c', c); print('Z', Z); print('c_d - q c_{d-2}', [c[d] - (q * c[d - 2] if d >= 2 else 0) for d in range(8)])
print('len sqfree', [len(list(squarefree_monics(d, q))) for d in range(1, 8)], 'len monics', [len(list(monics(d))) for d in range(1,8)])
print('jacobi(h, [1]) =', jacobi(h, [1], q), ' jacobi(h, h)=', jacobi(h, h, q))
