"""h225 (3): the cost model of the sub-piece method, as pure arithmetic (no locator needed).
Per piece at x: ell = (x^4/Y)^(1/3), A = Y/x^3, sub-piece length ell' = (A M)^(-1/2),
cost(M) = M (harmonics) + ell/M (corrections) + ell*sqrt(A*M) (sub-pieces, polylog each).
Minimise over M per piece, then sum over the band -> the d=2 rung's total exponent."""
import json, math
import numpy as np

def piece_cost(Y, x, Mgrid=None):
    ell = (x**4/Y)**(1/3)
    if ell < 1: return 1.0, 1.0, 1.0
    A = Y/x**3
    best = None
    lo = max(1.0, ell**0.05)
    for M in np.exp(np.linspace(math.log(lo), math.log(max(lo*2, ell)), 240)):
        c = M + ell/M + ell*math.sqrt(A*M)
        if best is None or c < best[0]: best = (c, M, ell)
    return best

def band_total(Y, z_exp=0.25):
    z = Y**z_exp; x = z; tot = 0.0; npc = 0; detail = []
    xmax = math.sqrt(Y)
    while x < xmax:
        ell = max(1.0, (x**4/Y)**(1/3))
        c, M, _ = piece_cost(Y, x)
        tot += c; npc += 1
        if npc % max(1, int(1e9)) == 0: pass
        x += ell
    return tot + z, npc

print("=== per-piece cost exponent at the top of the band (x = sqrt(Y)) ===")
print(f"{'Y':>9} {'ell':>12} {'M*':>11} {'cost':>11} {'cost/ell^.5':>12} {'subpieces':>11}")
rows = []
for k in (8, 10, 12, 16, 20, 24, 28, 32):
    Y = float(10**k); x = math.sqrt(Y)
    c, M, ell = piece_cost(Y, x)
    A = Y/x**3; lp = 1/math.sqrt(A*M); nsub = ell/lp
    rows.append(dict(Y=Y, ell=ell, Mstar=M, cost=c, ratio=c/ell**0.5, nsub=nsub))
    print(f"{Y:>9.0e} {ell:>12.4g} {M:>11.4g} {c:>11.4g} {c/ell**0.5:>12.4f} {nsub:>11.4g}")
ex = np.polyfit([math.log(r['Y']) for r in rows], [math.log(r['cost']) for r in rows], 1)[0]
exl = np.polyfit([math.log(r['ell']) for r in rows], [math.log(r['cost']) for r in rows], 1)[0]
print(f"  per-piece cost exponent in Y = {ex:.4f} (predicted 1/6 = 0.1667)")
print(f"  per-piece cost exponent in ell = {exl:.4f}  <-- this is c  (predicted 0.5)")

print("\n=== assembled d=2 rung: total over the band ===")
tots = []; Ys = [float(10**k) for k in (8, 10, 12, 14, 16, 18)]
for Y in Ys:
    T, npc = band_total(Y)
    tots.append(T)
    print(f"  Y={Y:.0e}: total={T:.5g}  pieces={npc}  Y^(1/3)={Y**(1/3):.5g}  Y^(1/4)={Y**0.25:.5g}")
e_all = np.polyfit(np.log(Ys), np.log(tots), 1)[0]
e_tail = np.polyfit(np.log(Ys[-3:]), np.log(tots[-3:]), 1)[0]
print(f"  total exponent: all {e_all:.4f}, last three {e_tail:.4f}  (predicted 1/3 = 0.3333, ladder hope 0.25)")

json.dump(dict(top_rows=rows, per_piece_exp_Y=float(ex), per_piece_exp_ell=float(exl),
               totals=[float(t) for t in tots], Ys=Ys,
               total_exp_all=float(e_all), total_exp_tail=float(e_tail)),
          open('cost.json','w'), indent=1)
print("\nwrote cost.json")
