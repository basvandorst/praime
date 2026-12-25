# Part 1: fractional-part fibre term E_a(p,h) = {p/a} - {(p+h)/a}: mean 0, variance {h/a}(1-{h/a}) over p mod a.
# Part 2: row counts R_2(x) = #{a <= sqrt x}, R_3(x) = #{(a,b): a <= b, a b^2 <= x}; exponents.
# Part 3: mean d_3 over windows vs (ln x)^2/2.
import numpy as np, math, json
rng = np.random.default_rng(1)
out = {}
x0 = 10**8
# Part 1
res = {}
for h in (1, 10, 100):
    for (A1, A2) in ((2, 100), (100, 10**4), (10**4-1000, 10**4)):
        P = rng.integers(x0, x0 + 10**6, size=20000)
        a = np.arange(A1, A2 + 1)
        E = np.zeros(len(P))
        for aa in a:
            E += (P % aa) / aa - ((P + h) % aa) / aa
        pred_var = sum(((h % aa) / aa) * (1 - (h % aa) / aa) for aa in a)
        res[f"h={h} a in [{A1},{A2}]"] = dict(mean=float(E.mean()), var=float(E.var()), pred_var=float(pred_var), se_mean=float(E.std() / math.sqrt(len(P))))
out["part1"] = res
# exact mean zero per a: sum over residues
assert all(abs(sum((r / a - ((r + h) % a) / a) for r in range(a))) < 1e-9 for a in range(2, 300) for h in (1, 7, 100))
# Part 2
def R3(x):
    s = 0
    a = 1
    while a * a * a <= x:
        bmax = math.isqrt(x // a)
        if bmax >= a: s += bmax - a + 1
        a += 1
    return s
rows = {}
for e in range(5, 11):
    x = 10**e
    r2 = math.isqrt(x); r3 = R3(x)
    rows[e] = dict(R2=r2, R3=r3, R3_over_x23=r3 / x**(2/3))
for e in range(6, 11):
    rows[e]["slope3"] = math.log10(rows[e]["R3"] / rows[e-1]["R3"])
out["part2"] = rows
# Part 3: mean d_3 on windows after x
def d3_window(lo, h):
    # d_3(n) = sum_{d|n} d(n/d); compute by divisor enumeration on the window
    n = np.arange(lo, lo + h)
    tot = np.zeros(h, dtype=np.int64)
    lim = math.isqrt(lo + h) + 1
    for a in range(1, lim):
        # divisors a of n with a <= sqrt(n): d_3(n) = sum_{ab=n} d(b) ... use d_3 = sum_{d|n} d(d) ; need d(d) of divisors: do simple sympy-free: d_3(n) via full divisor list
        pass
    return None
import sympy
d3 = {}
for e in (6, 8, 10):
    x = 10**e; h = 2000
    vals = [sympy.ntheory.factor_.divisor_count(n) for n in range(x, x + 1)]  # placeholder
    # d_3(n) = sum over divisors d of n of tau(d)
    s = 0
    for n in range(x, x + h):
        s += sum(sympy.divisor_count(d) for d in sympy.divisors(n))
    d3[e] = dict(mean_d3=float(s) / h, half_ln2=math.log(x)**2 / 2, mean_d2=float(sum(sympy.divisor_count(n) for n in range(x, x + h))) / h, ln=math.log(x))
out["part3"] = d3
json.dump(out, open("fibres.json", "w"), indent=1)
for k, v in out.items():
    print(k)
    for kk, vv in v.items(): print(" ", kk, vv)
