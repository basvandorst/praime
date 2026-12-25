# Per-family prime counts n_i(k) and signed sums B_i(k), class 1, windows a0.1 a0.3 a1.0 L; plus the HL k-conditioned mean
# Nbar_i(k) = sum_m 2/ln(y) prod_{q<=Q} F_q(k) with F_q = 1 - chi_q(-k s c)/(q-1) (q not | ck), q/(q-1) (q | c, q not | k), 1 (q | k, q not | c), 0 (q | k and q | c).
import numpy as np, math, sys, time
sys.path.insert(0, "/home/bas/praime/writeup/code/study/knots/z_vint")
from common import spf_sieve, factor, odd_squarefree, legendre_table
from sympy import primerange
XC = int(sys.argv[1]); tag = sys.argv[2]; Q = 3000
WIN = [("a0.1", 0.1), ("a0.3", 0.3), ("a1.0", 1.0), ("L", None)]; NW = len(WIN)
CORES = [c for c in range(1, 211) if 210 % c == 0]; cidx = {c: i for i, c in enumerate(CORES)}
top = int(4.2 * XC) + 20
spf = spf_sieve(int(1.06 * XC) + 2)
ks = odd_squarefree(int(0.95 * XC), int(1.05 * XC), spf); ks = ks[ks % 4 == 1]; nk = len(ks)
nmax = top
core = np.arange(nmax + 1, dtype=np.int64)
for q in range(2, int(nmax ** 0.5) + 1):
    q2 = q * q
    while True:
        m = core % q2 == 0; m[0] = False
        if not m.any(): break
        core[m] //= q2
famc = np.full(nmax + 1, -1, dtype=np.int64)
for c in CORES: famc[core == c] = cidx[c]
famc[0] = -1; del core
pr = np.array([p for p in primerange(5, top) if p % 4 == 1], dtype=np.int64)
def jac(k, arr):
    v = np.ones(len(arr), dtype=np.int8)
    for q in factor(int(k), spf): v = v * legendre_table(q)[arr % q]
    return v
def bounds(k, w):
    if WIN[w][1] is None: return 0, 4 * k
    a = WIN[w][1]; return int(math.ceil(k * (1 - a / 2))), int(math.ceil(k * (1 + a / 2)))
NF = 32
B = np.zeros((nk, NW, NF)); C = np.zeros((nk, NW, NF)); Hm = np.zeros((nk, NW, NF))   # Hm: sum_m 2/ln y (no local factors)
t0 = time.time()
for i, k in enumerate(ks):
    k = int(k); col = jac(k, pr).astype(np.float64)
    d = pr - k; fc = famc[np.abs(d)]; fam = np.where(fc >= 0, 2 * fc + (d < 0), -1)
    for w in range(NW):
        x1, x2 = bounds(k, w); i1 = int(np.searchsorted(pr, x1)); i2 = int(np.searchsorted(pr, x2))
        f = fam[i1:i2]; ok = f >= 0
        B[i, w] = np.bincount(f[ok], weights=col[i1:i2][ok], minlength=NF); C[i, w] = np.bincount(f[ok], minlength=NF)
    if i % 2000 == 0: print(f"k {i}/{nk} t={time.time()-t0:.0f}s", flush=True)
# HL means
QS = [q for q in primerange(3, Q)]
for fi in range(NF):
    c = CORES[fi // 2]; s = 1 if fi % 2 == 0 else -1
    loc = np.ones(nk)
    for q in QS:
        tab = legendre_table(q); kq = ks % q
        if c % q == 0:
            loc *= np.where(kq == 0, 0.0, q / (q - 1.0))
        else:
            chi = tab[(-kq * s * c) % q].astype(np.float64)
            loc *= np.where(kq == 0, 1.0, 1 - chi / (q - 1.0))
    ms = np.arange(2, int(math.sqrt(4 * ks.max() / c)) + 3, 2, dtype=np.float64)
    for w in range(NW):
        a = WIN[w][1]
        if a is None: x1 = np.zeros(nk); x2 = 4.0 * ks
        else: x1 = np.ceil(ks * (1 - a / 2)); x2 = np.ceil(ks * (1 + a / 2))
        for i0 in range(0, nk, 500):
            sl = slice(i0, i0 + 500); kk = ks[sl].astype(np.float64)[:, None]
            y = kk + s * c * ms[None, :] ** 2; ok = (y >= x1[sl][:, None]) & (y < x2[sl][:, None]) & (y > 4)
            Hm[sl, w, fi] = np.where(ok, 2.0 / np.log(np.where(ok, y, 9.0)), 0.0).sum(1) * loc[sl]
np.savez_compressed(f"famp_{tag}.npz", ks=ks, B=B, C=C, Hm=Hm, win=np.array([w[0] for w in WIN]))
print("done", round(time.time() - t0))
for w, (name, a) in enumerate(WIN):
    for fi in (0, 1, 2, 4, 12, 24):
        n = C[:, w, fi]; h = Hm[:, w, fi]
        print(f"{name:5s} fam {fi:2d} (c={CORES[fi//2]:3d} s={'+' if fi%2==0 else '-'}): E[n] {n.mean():7.3f}  HL {h.mean():7.3f}  ratio {n.mean()/h.mean():.4f} | E[n^2-n] {np.mean(n*n-n):8.2f}  E[HL^2] {np.mean(h*h):8.2f}  E[HL^2]-E[HL] {np.mean(h*h)-h.mean():8.2f} | Var(n) {n.var():7.2f} Var(HL) {h.var():7.2f} E[(n-HL)^2] {np.mean((n-h)**2):7.2f}")
