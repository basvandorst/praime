"""h275, unregistered extra: in characteristic 2, A_n = 2b_1 vanishes, so theta loses b_n."""
import sympy as sp, json
out = []
for n in range(2, 8):
    b = sp.symbols('b1:%d' % (n + 1)); s = sp.symbols('s')
    B = 1 + sum(b[i] * s ** (i + 1) for i in range(n))
    th = sp.expand(sp.Poly(sp.series(1 / B, s, 0, n + 2).removeO(), s).coeff_monomial(s ** (n + 1)))
    A_n = sp.expand(sp.diff(th, b[n - 1]))
    th2 = sp.Poly(th, *b).set_modulus(2)                 # reduce mod 2
    dep = b[n - 1] in th2.as_expr().free_symbols
    out.append({"n": n, "A_n": sp.sstr(A_n), "A_n_mod2": sp.sstr(sp.Poly(A_n, *b).set_modulus(2).as_expr()),
                "theta_mod2_depends_on_bn": bool(dep)})
    print("n=%d  A_n = %s   mod 2 -> %s   theta mod 2 uses b_n: %s"
          % (n, out[-1]["A_n"], out[-1]["A_n_mod2"], out[-1]["theta_mod2_depends_on_bn"]))
json.dump(out, open("char2x.json", "w"), indent=1)
