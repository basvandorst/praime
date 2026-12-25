# n = 4, exact per-point form on unramified s: 4*[irr] = (2 - r_s)(1 - chi2(disc_s)), r_s = # roots in F_q
# (wedge^2 std = std (x) sign for S_4).  Summed: 4*irr = sum_{unram s} (2 - r_s)(1 - chi2(disc_s)).
import itertools, sympy as sp
x, s = sp.symbols('x s')
for q in (11, 13, 17):
    chi = lambda a: 0 if a % q == 0 else (1 if pow(a, (q-1)//2, q) == 1 else -1)
    tot = bad = 0
    for co in itertools.islice(itertools.product(range(q), repeat=3), 0, 2000, 13):
        g = x**4 + sum(c*x**(i+1) for i, c in enumerate(co))
        D = sp.lambdify(s, sp.discriminant(g + s, x), 'math'); gv = [int(g.subs(x, a)) % q for a in range(q)]
        lhs = rhs = 0
        for sv in range(q):
            d = int(D(sv)) % q
            if d == 0: continue
            fl = sp.Poly(g + sv, x, modulus=q).factor_list()[1]
            lhs += 4*(len(fl) == 1); rhs += (2 - gv.count((-sv) % q))*(1 - chi(d))
        tot += 1; bad += lhs != rhs
    print("n=4 q=%d windows %d failures %d"%(q, tot, bad))
