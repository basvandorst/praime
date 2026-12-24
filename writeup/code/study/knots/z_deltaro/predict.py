# Derived prediction of Delta_z = E[S^prime] - delta_z E[S^(z)] for a cell, from the squares in the sieved window alone.
# No Legendre symbol of any prime is computed. argv: x1 x2 tag
import numpy as np, sys
from sympy import primerange
sys.path.insert(0, "/home/bas/praime/writeup/code/study/knots/z_vint")
from common import spf_sieve, factor, odd_squarefree
x1, x2, tag = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
xc = (x1 * x2) ** 0.5; kmin, kmax = int(0.9 * xc), int(1.1 * xc) + 1
spf = spf_sieve(max(kmax, x2) + 1)
ks = odd_squarefree(kmin, kmax + 1, spf); ks = ks[ks % 4 == 1]; K = len(ks)
js = np.arange(x1, x2, dtype=np.int64); js = js[js % 4 == 1]
smallest = spf[js]
P = sum(1 for p in primerange(x1, x2) if p % 4 == 1)
s0 = int(np.ceil(np.sqrt(x1))); s1 = int(np.floor(np.sqrt(x2 - 1)))
squares = [s for s in range(s0, s1 + 1) if s % 2 == 1]
print(f"[{tag}] cell [{x1},{x2}) xc={xc:.0f} K={K} P={P} odd squares s in [{s0},{s1}]: {len(squares)}")
def c_derived(s):
    v = 1.0
    for l in factor(s, spf): v *= l / (l + 1)
    return v
# cores of |s^2 - k| for the smooth/rough split (7-smooth)
def smooth7_mask(n):
    t = n.copy()
    for q in (2, 3, 5, 7):
        while True:
            z_ = (t % q == 0) & (t > 0)
            if not z_.any(): break
            t[z_] //= q
    # t is now the 7-rough part of n (not of its core); core 7-smooth <=> rough part of n is a square
    r = np.sqrt(t).round().astype(np.int64)
    return (r * r == t) & (n > 0)
out = {}
print(" z      J   delta   #sq   Delta_pred(total)   [z=7 also: smooth part, rough part]")
for z in (7, 13, 29, 71, 199, 499):
    m = smallest > z; J = int(m.sum()); delta = P / J
    sq = [s for s in squares if spf[s] > z]
    tot = -delta * sum(c_derived(s) for s in sq)
    line = f"{z:4d} {J:7d} {delta:.4f}  {len(sq):3d}   {tot:7.2f}"
    if z == 7:
        sm = ro = 0.0
        for s in sq:
            n = np.abs(ks - s * s); msm = smooth7_mask(n)
            g = np.array([1 if np.gcd(int(k), s) == 1 else 0 for k in ks])
            sm += (g * msm).sum() / K; ro += (g * (~msm)).sum() / K
        line += f"      smooth {-delta*sm:6.2f}  rough {-delta*ro:6.2f}"
        out["sm7"], out["ro7"] = -delta * sm, -delta * ro
    out[z] = tot; print(line)
np.save(f"pred_{tag}.npy", np.array([[z, out[z]] for z in (7, 13, 29, 71, 199, 499)] + [[-1, out["sm7"]], [-2, out["ro7"]]]))
