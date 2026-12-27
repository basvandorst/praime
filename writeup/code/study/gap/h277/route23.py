"""Routes 2 (CHG lattice) and 3 (eps-accurate engine + boundary correction)."""
import sys, os, json, math, random, statistics as st
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from core import piece_params, residues, band_pieces
import sympy as sp

print("=== P9: the two-variable form's Hessian (symbolic, exact) ===")
t, v, Y, x0 = sp.symbols('t v Y x0')
F = Y*(x0**2 - x0*t + t**2) - v*x0**3
H = sp.hessian(F, (t, v))
print("  F =", F, "   Hessian =", H.tolist(), "   det =", sp.simplify(H.det()))
print("  rank =", H.rank(), " -> rank 1, determinant identically 0 (no v^2 term)")

print("\n=== P6/P7: CHG range vs target count ===")
rnd = random.Random(77731 + 2)
rows = []
for lab, Yb in (("1e8", 10**8), ("1e9", 10**9), ("1e10", 10**10)):
    Yv = rnd.randrange(Yb, 2*Yb)
    for x in band_pieces(Yv, 12, 400)[:8]:
        l, D, M, W = piece_params(Yv, x)
        rows.append(dict(scale=lab, Y=Yv, x0=x, l=l, D=D, M=M, W=W,
                         chg=l/math.sqrt(D), targets=(W+1)/l))
print("  median l/sqrt(D) = %.3e  (max %.3e)  [P6 needs < 1e-3]"
      % (st.median([r["chg"] for r in rows]), max(r["chg"] for r in rows)))
print("  median (W+1)/l   = %.3e  (min %.3e)  [P7 needs >= 1e4]"
      % (st.median([r["targets"] for r in rows]), min(r["targets"] for r in rows)))

print("\n=== P8: roots per target, by exact enumeration over all t mod D (small x0) ===")
for x in (60, 100, 143):
    Yv = rnd.randrange(10**8, 10**9); D = x**3
    cnt = {}
    for tt in range(D):
        rv = (Yv*(x*x - x*tt + tt*tt)) % D
        cnt[rv] = cnt.get(rv, 0) + 1
    mx = max(cnt.values()); nz = len(cnt)
    print("  x0=%3d D=%8d: distinct residues %7d (%.4f of D), max roots per target %d, mean over hit %.3f"
          % (x, D, nz, nz/D, mx, D/nz))

print("\n=== P10: boundary-correction count at eps = 2^-20 ===")
eps = 2.0**-20; res = []
for lab, Yb in (("1e8", 10**8), ("1e9", 10**9), ("1e10", 10**10)):
    Yv = rnd.randrange(Yb, 2*Yb)
    for x in band_pieces(Yv, 12, 400)[:8]:
        l, D, M, W = piece_params(Yv, x)
        r = residues(Yv, x, l, D); dlt = max(1, int(eps*D))
        c = sum(1 for u in r if min(abs(u-W), abs(u-(D-W)), u, abs(D-1-u)) <= dlt)
        res.append((c, l, dlt))
zero = sum(1 for c, l, d in res if c == 0)
print("  eps*D in [%d, %d]; correction count 0 in %d/%d pieces (%.3f), max count %d"
      % (min(d for c,l,d in res), max(d for c,l,d in res), zero, len(res), zero/len(res),
         max(c for c,l,d in res)))
json.dump(dict(rows=rows, p10=[(c,l,d) for c,l,d in res]), open("route23.json","w"), indent=1)
