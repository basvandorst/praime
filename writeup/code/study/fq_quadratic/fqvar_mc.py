"""Monte Carlo over squarefree g (uniform) of V(q; n, d) for larger n, to test the transfer of the Z profile:
Z: g(u) = 1 - c(u)/ln P with c(1.15) ~ 2.5?, c(1.3) ~ 2.7, c(1.5) ~ 1.9, c(2.0) ~ 0.6, c(2.5) ~ 0.4 (independent moduli, P = 46829).
F_q[t] dictionary: ln P <-> n ln q, u = d/n.  FROZEN prediction H_univ: V(q; n, d) = 1 - c(d/n)/(n ln q) (+ O(1/n^2)).
Alternative H_pow: deficit decays like q^{-(d-n)/2} (exponentially in d - n), i.e. V(n, d) - 1 roughly halves per unit of d (q = 3).
"""
import sys, random, math
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
from fqvar import irreducibles, jacobi, pgcd, deriv, deg, trim

def rand_sqfree(d, q, rnd):
    while True:
        g = tuple(rnd.randrange(q) for _ in range(d)) + (1,)
        if deg(pgcd(g, deriv(g, q), q)) == 0: return g

def main(q, n, ds, nsamp, seed=3):
    rnd = random.Random(seed)
    irr = irreducibles(n, q); I = len(irr)
    print('q = %d, n = %d, I_n = %d, n ln q = %.3f, samples %d' % (q, n, I, n * math.log(q), nsamp), flush=True)
    cz = {1.15: 2.5, 1.3: 2.7, 1.5: 1.9, 2.0: 0.6, 2.5: 0.4}
    for d in ds:
        tot2 = 0.0; tot4 = 0.0; tot1 = 0.0
        for _ in range(nsamp):
            g = rand_sqfree(d, q, rnd)
            s = sum(jacobi(f, g, q) for f in irr)
            tot1 += s; tot2 += s * s; tot4 += s ** 4
        m2 = tot2 / nsamp; V = m2 / I; se = math.sqrt(max(tot4 / nsamp - m2 * m2, 0) / nsamp) / I
        u = d / n; cu = cz[min(cz, key=lambda k: abs(k - u))]
        print('  d = %2d  u = %.2f  V = %.4f +- %.4f   mean S = %+.3f   (1 - V) n ln q = %+.2f   H_univ c(u) ~ %.1f -> V ~ %.3f'
              % (d, u, V, se, tot1 / nsamp, (1 - V) * n * math.log(q), cu, 1 - cu / (n * math.log(q))), flush=True)

if __name__ == '__main__':
    q = int(sys.argv[1]); n = int(sys.argv[2]); nsamp = int(sys.argv[3])
    ds = [int(x) for x in sys.argv[4].split(',')]
    main(q, n, ds, nsamp)
