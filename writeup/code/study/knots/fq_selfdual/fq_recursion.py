# Check of the functional-equation recursion for the self-dual pair term:
#   Pi(n, n) = (q - 1) W_<=(n-3) - A(n-2) - A(n-1),   A(d) = sum_{i >= 0, 2i <= d} q^i Pi(n, d - 2i),   W_<=(j) = sum_{d <= j} A(d),   Pi(n, 0) = I_n^2 - I_n,
# where Pi(n, d) = sum over squarefree monic g of degree d of [S_g(n)^2 - I_n(g)]  (d >= 1).  Also checks Pi(n, n+1) = q Pi(n, n).
import sys
sys.path.insert(0, '/home/bas/praime/writeup/code/study/fq_quadratic'); from fqvar import jacobi, irreducibles, squarefree_monics
q = int(sys.argv[1]); ns = [int(x) for x in sys.argv[2].split(',')]
for n in ns:
    irr = irreducibles(n, q); I = len(irr); Pi = {0: I * I - I}
    for d in range(1, n + 2):
        tot = 0
        for g in squarefree_monics(d, q):
            v = [jacobi(f, g, q) for f in irr]; s = sum(v); tot += s * s - sum(1 for x in v if x)
        Pi[d] = tot
    A = lambda d: sum(q ** i * Pi[d - 2 * i] for i in range(0, d // 2 + 1))
    W = lambda j: sum(A(d) for d in range(0, j + 1))
    pred = (q - 1) * W(n - 3) - A(n - 2) - A(n - 1)
    print('q=%d n=%d I_n=%d: Pi(n,d) for d=0..%d: %s | recursion: (q-1)W(n-3) - A(n-2) - A(n-1) = %d, Pi(n,n) = %d, %s | Pi(n,n+1) = %d = q Pi(n,n)? %s' % (q, n, I, n + 1, [Pi[d] for d in range(n + 2)], pred, Pi[n], 'PASS' if pred == Pi[n] else 'FAIL', Pi[n + 1], 'PASS' if Pi[n + 1] == q * Pi[n] else 'FAIL'), flush=True)
