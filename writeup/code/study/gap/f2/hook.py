# Base-extension direction at k = 1 (window {g + s : s in F_q}, size h = q), q prime > n.
# Proved: for squarefree f, [f irreducible] = (1/n) det(1 - Frob | std) = (1/n) sum_i (-1)^i chi_{wedge^i std}(Frob).
# n = 3: 3*irr = q + sum_s chi2(disc_s) - T      (T = # s with a triple root; sum_s (r_s - 1) = 0 exactly)
# n = 4: 4*irr = q + sum_x chi2(disc_{s(x)}) - 2 sum_s chi2(disc_s) + (ramified correction, |.| <= 3 per ramified s)
#        with s(x) = -g(x): two curves, y^2 = disc(s) (cubic in s) and y^2 = disc(s(x)) (genus <= 2 after removing g'(x)^2).
import itertools, sympy as sp
x, s = sp.symbols('x s')
def run(n, q, lim):
    chi = lambda a: 0 if a % q == 0 else (1 if pow(a, (q-1)//2, q) == 1 else -1)
    tot = exact = maxdev = 0
    for co in itertools.islice(itertools.product(range(q), repeat=n-1), lim):
        g = x**n + sum(c*x**(i+1) for i, c in enumerate(co))
        D = sp.lambdify(s, sp.discriminant(g + s, x), 'math')
        gv = [int(g.subs(x, a)) % q for a in range(q)]
        irr = 0; A = 0; ram = 0; trip = 0
        fac = {}
        for sv in range(q):
            d = int(D(sv)) % q; A += chi(d); ram += d == 0
            f = sp.Poly(g + sv, x, modulus=q); fl = f.factor_list()[1]
            irr += (len(fl) == 1 and fl[0][1] == 1)
            trip += any(e >= 3 for _, e in fl)
        B = sum(chi(int(D((-gv[a]) % q))) for a in range(q))
        dev = n*irr - (q + A - trip) if n == 3 else n*irr - (q + B - 2*A)
        tot += 1; exact += dev == 0; maxdev = max(maxdev, abs(dev) - (0 if n == 3 else 3*ram))
    print("n=%d q=%d windows %d  identity exact in %d  max |deviation| beyond ramified allowance %d"%(n, q, tot, exact, maxdev))
run(3, 7, 49); run(3, 13, 169); run(4, 11, 150); run(4, 13, 150)
