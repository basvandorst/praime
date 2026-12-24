# Check of the exact first moment: for odd prime n >= 5 and g over squarefree monic of degree n-1, sum_g S_g(n) = 0 (so E[tr Frob^n] = -1).
import sys, time
sys.path.insert(0, '/home/bas/praime/writeup/code/study/fq_quadratic'); from fqvar import jacobi, irreducibles, squarefree_monics
for q, n in [(3, 5), (5, 5), (3, 7), (7, 5), (3, 3), (5, 3), (7, 3), (11, 3)]:
    t = time.time(); irr = irreducibles(n, q); gs = list(squarefree_monics(n - 1, q))
    tot = 0; tot2 = 0
    for g in gs:
        S = sum(jacobi(f, g, q) for f in irr); tot += S; tot2 += S * S
    I = len(irr); G = len(gs)
    print('q=%d n=%d: #g=%d I=%d  sum_g S_g = %d  (theorem: 0 for n>=5; n=3: -q*#g/... = %s)  sum S^2 = %d  Pi = %d  [%.1fs]' % (q, n, G, I, tot, '-#g' if n == 3 else '', tot2, tot2 - I * G, time.time() - t), flush=True)
