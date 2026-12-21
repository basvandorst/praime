"""Class analysis of triple.c output: per k_lin(g) the four-point residual rho, its connected-triple share rho3,
the remainder rho4 = rho - rho3 (connected four-point term), the triple pinning sum, all in Poisson units
phi = -sum / sum(base S2) with 64 hash-block errors; and the 27 x 27 cell table of the connected triple term e3.
Usage: triple_cls.py g_file cells_file q n I"""
import sys, math
import numpy as np
gfile, cfile, q, n, I = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
N = q ** n; base = I * I / N
G = np.loadtxt(gfile)            # g klin S2 eps nd hl lin rho rho3 pin
g = G[:, 0].astype(int); k = G[:, 1].astype(int); S2 = G[:, 2]; rho = G[:, 7]; rho3 = G[:, 8]; pin = G[:, 9]
rho4 = rho - rho3
blk = ((g * 2654435761) >> 7) % 64
HL4tot = G[:, 5].sum()
print(f"q={q} n={n} N={N} I={I} rows={len(g)} (g < {g.max()+1}); total rho = {rho.sum():.3f}, rho3 = {rho3.sum():.3f}, "
      f"rho4 = {rho4.sum():.3f}; r_K (this g range) = {N*rho.sum()/HL4tot:.4f}")
print(" k  #g   phi(rho)        phi3(triple)     phi4(connected 4)   pin/(base S)      hl share")
for kk in range(q + 1):
    m = k == kk
    if not m.any(): continue
    WP = (base * S2[m]).sum()
    def ph(x):
        b = np.bincount(blk[m], weights=x[m], minlength=64); s = b.sum(); sd = math.sqrt(((b - s/64)**2).sum() * 64 / 63)
        return -s / WP, sd / WP
    a, da = ph(rho); b, db = ph(rho3); c, dc = ph(rho4); p, dp = ph(pin)
    print(f" {kk} {m.sum():5d}  {a:+.4f}({da:.4f})  {b:+.4f}({db:.4f})  {c:+.4f}({dc:.4f})     {p:+.4f}({dp:.4f})    {G[m,5].sum()/HL4tot:.4f}")
WP = (base * S2).sum()
print(f" all {len(g):4d}  phi={-rho.sum()/WP:+.4f}  phi3={-rho3.sum()/WP:+.4f}  phi4={-rho4.sum()/WP:+.4f}  pin={-pin.sum()/WP:+.4f}")
# cells
C = np.loadtxt(cfile)            # cell_g cell_g2 count sumA3 sumHL3 sumHL3_super sumHL3_e3
cg = C[:, 0].astype(int); c2 = C[:, 1].astype(int); cnt = C[:, 2]; A3 = C[:, 3]; H3 = C[:, 4]; HS = C[:, 5]; He = C[:, 6]
def kl(c):
    return sum(1 for _ in range(q) if (c // q**_) % q == 0)
print(f"\ncells: sum A3 = {A3.sum():.0f} (identity I(I-1)(I-2) = {I*(I-1)*(I-2)}), sum HL3 = {H3.sum():.1f}, "
      f"sum HL3(1+eps) = {HS.sum():.1f}, total connected sum HL3 e3 = {He.sum():.2f} ({He.sum()/H3.sum()*100:+.4f} % of HL3)")
# aggregate by (k_lin(g), k_lin(g2), k_lin(g2-g)) is not available from cells; aggregate by (k_lin g, k_lin g2) and by zero/nonzero HL3
kg = np.array([kl(c) for c in cg]); k2 = np.array([kl(c) for c in c2])
print(" mean e3 (weighted by HL3) by (k_lin g, k_lin g2); cells with HL3 = 0 excluded:")
hdr = "      " + "".join(f"  k2={j}     " for j in range(q + 1)); print(hdr)
for i in range(q + 1):
    row = f" kg={i}"
    for j in range(q + 1):
        m = (kg == i) & (k2 == j) & (H3 > 0)
        row += f"  {He[m].sum()/H3[m].sum():+.5f}  " if m.any() else "     -      "
    print(row)
# the 27 x 27 table itself: e3 mean per cell, with the count
np.set_printoptions(linewidth=250, precision=3, suppress=True)
M = np.full((27, 27), np.nan)
for a, b, h, e in zip(cg, c2, H3, He):
    if h > 0: M[a, b] = e / h
print("\n27 x 27 mean e3 per cell (rows g class, columns g2 class; class index = 9 g(0) + 3 g(1) + g(2)); nan = impossible triple:")
print(M)
