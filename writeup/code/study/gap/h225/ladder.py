"""h225 (1): the ladder total when each piece is charged its OWN length.
h223's theory.py used ell at x ~ z for every piece; pieces at large x are longer.
Symbolic threshold + numeric summation over a real band."""
import json
import sympy as sp
import numpy as np

out = {}

# ---------- symbolic ----------
Y, z, x, c, d = sp.symbols('Y z x c d', positive=True)
ell = (x**(d+2)/Y)**(1/(d+1))
integrand = sp.simplify(ell**(c-1))                     # pieces per dx  x  cost per piece
print("integrand ell^(c-1) =", integrand)
a_exp = sp.simplify(-sp.log(integrand.subs(Y,1))/sp.log(x))   # exponent a with integrand = x^-a
print("a(d,c) =", sp.simplify((d+2)*(1-c)/(d+1)), " (check:", sp.simplify(a_exp), ")")
out['a_formula'] = str(sp.simplify((d+2)*(1-c)/(d+1)))

# top-dominated exponent  1/2 - d(1-c)/(2(d+1))
top = sp.simplify(sp.Rational(1,2) - d*(1-c)/(2*(d+1)))
print("top-dominated total exponent =", top)
out['top_formula'] = str(top)
tab = {}
for dv in [1,2,3,5]:
    for cv in [0, sp.Rational(1,4), sp.Rational(1,2), sp.Rational(3,4), sp.Rational(9,10)]:
        a = sp.Rational((dv+2),(dv+1))*(1-cv)
        thr = sp.Rational(1, dv+2)
        if cv < thr:   e, who = sp.Rational(1, dv+2), 'bottom (ladder)'
        elif cv > thr: e, who = sp.simplify(top.subs({d:dv, c:cv})), 'TOP'
        else:          e, who = sp.Rational(1, dv+2), 'critical (log)'
        tab[f"d{dv}_c{cv}"] = (str(e), who, str(sp.nsimplify(a)))
        print(f"  d={dv} c={cv}: a={float(a):.3f} total=Y^{e} [{who}]")
out['table'] = tab

# ---------- numeric: sum over a real band, d=2 ----------
def total_ops(Yv, cv, z_exp=None, dv=2):
    """walk the pieces of the band from z to sqrt(Y), charging ell(x)^c each."""
    z = Yv**(1.0/(dv+2)) if z_exp is None else Yv**z_exp
    x = z; tot = 0.0; npieces = 0
    xmax = np.sqrt(Yv)
    while x < xmax:
        L = (x**(dv+2)/Yv)**(1.0/(dv+1))
        L = max(L, 1.0)
        tot += L**cv
        npieces += 1
        x += L
    return tot + z, npieces, z

print("\n=== numeric band sum, d=2 (cost = sum over pieces of ell^c + z) ===")
Ys = [float(10**k) for k in (8,10,12,14,16,18,20,22,24)]
num = {}
for cv in (0.0, 0.25, 0.5, 0.75):
    tots = []
    for Yv in Ys:
        T, npc, zz = total_ops(float(Yv), cv)
        tots.append(T)
    lo = np.polyfit(np.log(Ys[-5:]), np.log(tots[-5:]), 1)[0]
    allf = np.polyfit(np.log(Ys), np.log(tots), 1)[0]
    pred = 1/4 if cv < 0.25 else (0.5 - 2*(1-cv)/6)
    num[f"c{cv}"] = dict(exps_tail=round(float(lo),4), exp_all=round(float(allf),4),
                         predicted=round(float(pred),4), totals=[float(t) for t in tots])
    print(f"  c={cv}: fitted exponent (last 5) {lo:.4f}, all {allf:.4f}, predicted {pred:.4f}")
out['numeric_d2'] = num

# z-independence check for c > 1/4 (top-dominated => z does not matter)
print("\n=== z-dependence at c=0.5, Y=1e16 (top-dominated => flat) ===")
zd = {}
for ze in (0.20, 0.25, 0.30, 0.35):
    T, npc, zz = total_ops(1e16, 0.5, z_exp=ze)
    zd[str(ze)] = float(T)
    print(f"  z=Y^{ze}: total={T:.4g}  pieces={npc}")
out['z_dependence_c05_1e16'] = zd
print("\n=== z-dependence at c=0.0, Y=1e16 (bottom-dominated => minimum at 1/4) ===")
zd0 = {}
for ze in (0.20, 0.25, 0.30, 0.35):
    T, npc, zz = total_ops(1e16, 0.0, z_exp=ze)
    zd0[str(ze)] = float(T)
    print(f"  z=Y^{ze}: total={T:.4g}  pieces={npc}")
out['z_dependence_c00_1e16'] = zd0

json.dump(out, open('ladder.json','w'), indent=1)
print("\nwrote ladder.json")
