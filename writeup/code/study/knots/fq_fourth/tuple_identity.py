# Per-4-tuple identities, h = f1 f2 f3 f4 (distinct irreducibles of degree n), c_j = sum_{g monic deg j} chi_h(g), Z_d = sum_{g sqfree monic deg d} chi_h(g):
# (b) Z_d = c_d - q c_{d-2} (d < 2n), Z_{2n} = c_{2n} - q c_{2n-2} + 4, Z_{2n+1} = c_{2n+1} - q c_{2n-1} + 4 c_1;
# (c) sum_{d=0}^{2n} Z_d = 4 (uses the functional equation at the centre, p_{2n} = q p_{2n-2});  (d) Z_{2n+1} = q Z_{2n} + 4 (c_1 - q).
import sys, itertools
sys.path.insert(0, '/home/bas/praime/writeup/code/study/fq_quadratic'); from fqvar import jacobi, irreducibles, squarefree_monics
q = int(sys.argv[1]); n = int(sys.argv[2]); maxt = int(sys.argv[3]) if len(sys.argv) > 3 else 10**9
irr = irreducibles(n, q)
def polymul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): r[i + j] = (r[i + j] + x * y) % q
    return r
def monics(d):
    for tail in itertools.product(range(q), repeat=d): yield list(tail) + [1]
ok = {'b': 0, 'c': 0, 'd': 0}; cnt = 0
for tup in itertools.combinations(irr, 4):
    h = tup[0]
    for f in tup[1:]: h = polymul(h, f)
    c = [1] + [sum(jacobi(h, g, q) for g in monics(j)) for j in range(1, 2 * n + 2)]  # c_0 = 1 (library gives 0 for g = 1)
    Z = [1] + [sum(jacobi(h, g, q) for g in squarefree_monics(d, q)) for d in range(1, 2 * n + 2)]
    pred = [c[d] - (q * c[d - 2] if d >= 2 else 0) for d in range(2 * n)] + [c[2 * n] - q * c[2 * n - 2] + 4, c[2 * n + 1] - q * c[2 * n - 1] + 4 * c[1]]
    ok['b'] += Z == pred; ok['c'] += sum(Z[:2 * n + 1]) == 4; ok['d'] += Z[2 * n + 1] == q * Z[2 * n] + 4 * (c[1] - q); cnt += 1
    if cnt >= maxt: break
print('q=%d n=%d tuples=%d pass: b=%d c=%d d=%d' % (q, n, cnt, ok['b'], ok['c'], ok['d']), flush=True)
