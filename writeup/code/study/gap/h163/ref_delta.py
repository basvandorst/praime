# gapH163: the uniform saving exponent delta(eta) = min over weight-carrying blocks of -e(a,b), with
# q = Y^a, dyadic block p' ~ Y^b, a <= b, a + b <= 1/3 (n <= n_max), b <= a + 0.18 (band), b >= eta (blocks with p' < Y^eta excluded:
# at most Y^(2 eta) directions).  Pairs: A^m (m <= 12) and B of the bases (0,1), (1/2,1/2), (1/6,2/3), Bourgain, Huxley.
# Smooth part: inner length P = Y^b.  Arithmetic part (residue classes mod q): inner length Y^(b-a).
import json, numpy as np
def A(k, l): return (k / (2 * k + 2), (k + l + 1) / (2 * k + 2))
def B(k, l): return (l - 0.5, k + 0.5)
base = [(0.0, 1.0), (0.5, 0.5), (1/6, 2/3), (13/84, 55/84), (32/205, 269/410)]
pairs = set()
for p in base:
    cur = p
    for m in range(0, 13):
        pairs.add(cur); pairs.add(B(*cur)); cur = A(*cur)
pairs = sorted(pairs)
def e_smooth(a, b):
    f = (1 + a + b) / 2
    return min(k * (f - b) + (l - 1) * b for k, l in pairs)
def e_arith(a, b):
    f = (1 + a + b) / 2; L = b - a
    if L <= 0: return 0.0
    return min(k * (f - L) + (l - 1) * L for k, l in pairs)
out = {}
grid = np.linspace(0, 1/3, 334)
for eta in (0.05, 0.08, 0.1, 0.125, 0.15):
    worst_s = (-1e9, None); worst_a = (-1e9, None)
    for a in grid:
        if a > 1/6: break
        for b in grid:
            if b < max(a, eta) or b > min(1/3 - a, a + 0.18) + 1e-12: continue
            es = e_smooth(a, b); ea = e_arith(a, b)
            if es > worst_s[0]: worst_s = (es, (round(float(a), 4), round(float(b), 4)))
            if ea > worst_a[0]: worst_a = (ea, (round(float(a), 4), round(float(b), 4)))
    out[str(eta)] = dict(delta_smooth=-worst_s[0], at=worst_s[1], delta_arith=-worst_a[0], at_arith=worst_a[1], excluded_exponent=2 * eta)
    print(f"eta={eta}: smooth part: worst block e={worst_s[0]:+.6f} at (a,b)={worst_s[1]}  -> delta_smooth={-worst_s[0]:.6f}; excluded directions <= Y^{2*eta:.3f}; "
          f"arithmetic (residue-split) part: worst e={worst_a[0]:+.6f} at {worst_a[1]}")
# where does the arithmetic residue-split lose entirely (e >= 0)?  region b - a small: report the share of the (a,b) area with e_arith >= -1e-6 for b>=0.1
cnt = 0; tot = 0
for a in grid:
    if a > 1/6: break
    for b in grid:
        if b < max(a, 0.1) or b > min(1/3 - a, a + 0.18) + 1e-12: continue
        tot += 1; cnt += (e_arith(a, b) >= -1e-9)
print(f"arithmetic part: fraction of the (a,b) grid (b >= 0.1) with no residue-split saving: {cnt/tot:.3f} (these are the blocks with b - a below about {min([b-a for a in grid for b in grid if b>=max(a,0.1) and b<=min(1/3-a,a+0.18)+1e-12 and e_arith(a,b)<-1e-9], default=float('nan')):.3f})")
# the (1/6,2/3)-only picture for comparison
def e16(a, b):
    f = (1 + a + b) / 2; return (1/6) * (f - b) - (1/3) * b
print("(1/6,2/3) only: top block e(a, 1/3-a) = 0 at a =", round(float(min(grid, key=lambda a: abs(e16(a, 1/3 - a)))), 4), "; square block e(a,a) at a=1/6:", round(e16(1/6, 1/6), 4))
json.dump(out, open('ref_delta.json', 'w'), indent=1)
