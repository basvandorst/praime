# As z_synth/synth_measure.py, plus (int mode) the per-k square contributions Qsm, Qro: sum over perfect squares s^2 in the window
# (s odd, spf(s) > 7, i.e. s^2 in the sieved set) of (s^2/k) in {0,1}, split by the 7-smoothness of the core of |s^2 - k|.
import numpy as np, math, sys, time
sys.path.insert(0, "/home/bas/praime/writeup/code/study/knots/z_vint")
from common import spf_sieve, factor, odd_squarefree, legendre_table
from sympy import primerange
XC = int(sys.argv[1]); stride = int(sys.argv[2]); mode = sys.argv[3]; tag = sys.argv[4]
A = [0.1, 0.3, 0.5, 1.0, 2.0]; NW = len(A) + 1; NG = 16
top = int(4.2 * XC) + 20
spf = spf_sieve(int(1.06 * XC) + 2)
ks = odd_squarefree(int(0.95 * XC), int(1.05 * XC), spf)[::stride]; nk = len(ks)
nmax = top
core = np.arange(nmax + 1, dtype=np.int64)
for q in range(2, int(nmax ** 0.5) + 1):
    q2 = q * q
    while True:
        m = core % q2 == 0; m[0] = False
        if not m.any(): break
        core[m] //= q2
lpf = np.zeros(nmax + 1, dtype=np.int64)
for q in primerange(2, nmax + 1): lpf[q::q] = q
smooth = (lpf[core] <= 7); smooth[0] = False
del lpf, core
if mode == "prime":
    el = np.array([p for p in primerange(5, top) if p % 4 == 1], dtype=np.int64)
else:
    el = np.arange(1, top, 4, dtype=np.int64)
    for q in (3, 5, 7): el = el[el % q != 0]
NE = len(el)
sq = np.zeros(NE, dtype=bool)
if mode != "prime":
    r = np.sqrt(el).round().astype(np.int64); sq = (r * r == el)
ise = np.zeros(top + 1, dtype=bool); ise[el] = True
grp = np.arange(NE) % NG if mode == "prime" else np.zeros(NE, dtype=np.int64)
NGm = NG if mode == "prime" else 1
def jac(k, arr):
    v = np.ones(len(arr), dtype=np.int8)
    for q in factor(int(k), spf): v = v * legendre_table(q)[arr % q]
    return v
def bounds(k, w):
    if w == NW - 1: return 0, 4 * k
    a = A[w]; return int(math.ceil(k * (1 - a / 2))), int(math.ceil(k * (1 + a / 2)))
Ssm = np.zeros((nk, NW, NGm)); Sro = np.zeros((nk, NW, NGm)); Nsm = np.zeros((nk, NW, NGm)); Nro = np.zeros((nk, NW, NGm))
Cro = np.zeros((nk, NW)); Csm = np.zeros((nk, NW)); Qsm = np.zeros((nk, NW)); Qro = np.zeros((nk, NW)); Nq = np.zeros((nk, NW))
t0 = time.time()
for i, k in enumerate(ks):
    k = int(k)
    col = jac(k, el).astype(np.int64)
    an = np.abs(el - k); sm = smooth[an]
    csm = np.zeros((NGm, NE + 1), dtype=np.int64); cro = np.zeros((NGm, NE + 1), dtype=np.int64)
    nsm = np.zeros((NGm, NE + 1), dtype=np.int64); nro = np.zeros((NGm, NE + 1), dtype=np.int64)
    for g_ in range(NGm):
        sel = (grp == g_) if NGm > 1 else np.ones(NE, dtype=bool)
        csm[g_, 1:] = np.cumsum(col * (sm & sel)); cro[g_, 1:] = np.cumsum(col * (~sm & sel))
        nsm[g_, 1:] = np.cumsum((sm & sel).astype(np.int64)); nro[g_, 1:] = np.cumsum((~sm & sel).astype(np.int64))
    if mode != "prime":
        qsm = np.concatenate([[0], np.cumsum(col * (sq & sm))]); qro = np.concatenate([[0], np.cumsum(col * (sq & ~sm))]); nq = np.concatenate([[0], np.cumsum(sq.astype(np.int64))])
    partner = 2 * k - el; okp = (partner >= 1) & (partner <= top); pp = np.where(okp, ise[np.clip(partner, 0, top)], False)
    for w in range(NW):
        x1, x2 = bounds(k, w)
        p1 = int(np.searchsorted(el, x1)); p2 = int(np.searchsorted(el, x2))
        Ssm[i, w] = csm[:, p2] - csm[:, p1]; Sro[i, w] = cro[:, p2] - cro[:, p1]
        Nsm[i, w] = nsm[:, p2] - nsm[:, p1]; Nro[i, w] = nro[:, p2] - nro[:, p1]
        if mode != "prime":
            Qsm[i, w] = qsm[p2] - qsm[p1]; Qro[i, w] = qro[p2] - qro[p1]; Nq[i, w] = nq[p2] - nq[p1]
        inw = np.zeros(NE, dtype=bool); inw[p1:p2] = True
        mir = inw & pp & (partner >= x1) & (partner < x2)
        Cro[i, w] = int((mir & ~sm).sum()); Csm[i, w] = int((mir & sm).sum())
    if i % 2000 == 0: print(f"[{tag} {mode}] k {i}/{nk} t={time.time()-t0:.0f}s", flush=True)
np.savez_compressed(f"{tag}_{mode}.npz", ks=ks, Ssm=Ssm, Sro=Sro, Nsm=Nsm, Nro=Nro, Cro=Cro, Csm=Csm, Qsm=Qsm, Qro=Qro, Nq=Nq, A=np.array(A))
print("done", round(time.time() - t0))
